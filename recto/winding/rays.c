/* SPDX-License-Identifier: MIT
   Exact intersections with complete triangulated quads. No ink scores enter.
   Compile with cc -std=c99 -O3 -ffp-contract=off -fPIC -shared rays.c -o rays.so -lm */
#include <stdint.h>
#include <stdlib.h>
#include <limits.h>
#include <math.h>

typedef struct { double x, y, z; } Vec;
static inline Vec sub(Vec a, Vec b) { return (Vec){a.x-b.x,a.y-b.y,a.z-b.z}; }
static inline Vec add(Vec a, Vec b) { return (Vec){a.x+b.x,a.y+b.y,a.z+b.z}; }
static inline Vec scale(Vec a, double s) { return (Vec){a.x*s,a.y*s,a.z*s}; }
static inline Vec cross(Vec a, Vec b) { return (Vec){
    a.y*b.z-a.z*b.y, a.z*b.x-a.x*b.z, a.x*b.y-a.y*b.x}; }
static inline double dot(Vec a, Vec b) { return a.x*b.x+a.y*b.y+a.z*b.z; }
static inline double sq(Vec a) { return dot(a,a); }
static inline int finite3(Vec a) { return isfinite(a.x)&&isfinite(a.y)&&isfinite(a.z); }
static inline int valid(Vec a) { return finite3(a)&&a.x>=0&&a.y>=0&&a.z>=0; }

typedef struct {
    double t, u, v, second, grazing, min_cos, max_cos, confidence;
    int32_t chart, piece;
} Hit;
size_t bridge_itemsize(void) { return sizeof(Hit); }

/* Queries are indexed in spatial bins. A broad-phase hash collision is harmless
   because physical membership in the bin and the full ray are both checked. */
typedef struct {
    const Vec *q, *n;
    Hit *result;
    int32_t *head, *next;
    uint32_t mask;
    int32_t pieces;
    Vec lo,hi;
    double guard;
} Context;
static inline uint32_t bucket(int x,int y,int z,uint32_t m) {
    return (((uint32_t)x*73856093u)^((uint32_t)y*19349663u)^((uint32_t)z*83492791u)) & m;
}
#define BIN 10.0
#define EPS 1e-8
#define TOL 1e-7
static inline int cell(double x) { return (int)floor(x/BIN); }

void bridge_free(Context *c) {
    if(c){ free(c->head); free(c->next); free(c); }
}
Context *bridge_index(const Vec *q,const Vec *n,Hit *r,int32_t count,double guard) {
    Context *c=calloc(1,sizeof(Context));
    if(!c) return NULL;
    uint32_t size=1024;
    while(size<(uint32_t)count) size*=2;
    c->head=malloc((size_t)size*sizeof(int32_t));
    c->next=malloc((size_t)count*sizeof(int32_t));
    if(!c->head||!c->next){bridge_free(c);return NULL;}
    c->q=q; c->n=n; c->result=r; c->guard=guard; c->mask=size-1;
    c->lo=c->hi=q[0];
    for(uint32_t j=0;j<size;j++) c->head[j]=-1;
    for(int i=0;i<count;i++){
        Vec p=q[i];
        uint32_t k=bucket(cell(p.x),cell(p.y),cell(p.z),c->mask);
        c->next[i]=c->head[k]; c->head[k]=i;
        c->lo=(Vec){fmin(c->lo.x,p.x),fmin(c->lo.y,p.y),fmin(c->lo.z,p.z)};
        c->hi=(Vec){fmax(c->hi.x,p.x),fmax(c->hi.y,p.y),fmax(c->hi.z,p.z)};
        r[i]=(Hit){INFINITY,NAN,NAN,INFINITY,INFINITY,NAN,NAN,NAN,-1,-1};
    }
    return c;
}

static int root(int32_t *parent,int a) {
    while(a!=parent[a]) { parent[a]=parent[parent[a]]; a=parent[a]; }
    return a;
}
static void join(int32_t *p,int a,int b) {
    int u=root(p,a), v=root(p,b);
    if(u<v) p[v]=u;
    else if(v<u) p[u]=v;
}

/* Clip coplanar rays against all three barycentric half-spaces. */
static inline int clip(double w,double slope,double *lo,double *hi) {
    if(fabs(slope)<1.e-14) return w>=-EPS;
    double bound=(-EPS-w)/slope;
    if(slope>0) *lo=fmax(*lo,bound);
    else *hi=fmin(*hi,bound);
    return *lo<=*hi;
}

/* Keep the closest two distinct local sheets. The shared diagonal, edges and
   vertices of a single chart piece have the same continuous material UV.
   Separate exports remain alternatives, even if they coincide perfectly. */
static inline void register_hit(Hit *h,double t,double u,double v,double cs,
                  double confidence,int chart,int piece) {
    if(h->piece==piece && fabs(t-h->t)<=TOL &&
       fabs(u-h->u)<=TOL && fabs(v-h->v)<=TOL){
        h->min_cos=fmin(h->min_cos,cs);
        h->max_cos=fmax(h->max_cos,cs);
        h->confidence=fmin(h->confidence,confidence);
        return;
    }
    if(fabs(t)<fabs(h->t)){
        double second=fmin(h->second,fabs(h->t));
        *h=(Hit){t,u,v,second,h->grazing,cs,cs,confidence,chart,piece};
    } else h->second=fmin(h->second,fabs(t));
}

static void triangle(Context *m,Vec a,Vec b,Vec c,double ca,double cb,double cc,
                     int col,int row,int half,int chart,int piece,int face) {
    double g=m->guard+TOL;
    Vec lo={fmin(a.x,fmin(b.x,c.x))-g,fmin(a.y,fmin(b.y,c.y))-g,fmin(a.z,fmin(b.z,c.z))-g};
    Vec hi={fmax(a.x,fmax(b.x,c.x))+g,fmax(a.y,fmax(b.y,c.y))+g,fmax(a.z,fmax(b.z,c.z))+g};
    if(hi.x<m->lo.x||hi.y<m->lo.y||hi.z<m->lo.z||
       lo.x>m->hi.x||lo.y>m->hi.y||lo.z>m->hi.z) return;
    Vec ab=sub(b,a),ac=sub(c,a),h=cross(ab,ac);
    double inv=1/sq(h);
    Vec unit=scale(h,sqrt(inv));
    Vec db=scale(cross(ac,h),inv),dc=scale(cross(h,ab),inv);
    for(int z=cell(lo.z);z<=cell(hi.z);z++)
    for(int y=cell(lo.y);y<=cell(hi.y);y++)
    for(int x=cell(lo.x);x<=cell(hi.x);x++){
        uint32_t key=bucket(x,y,z,m->mask);
        for(int i=m->head[key];i>=0;i=m->next[i]){
            Vec p=m->q[i];
            if(p.x<lo.x||p.x>hi.x||p.y<lo.y||p.y>hi.y||p.z<lo.z||p.z>hi.z)continue;
            if(cell(p.x)!=x||cell(p.y)!=y||cell(p.z)!=z)continue;
            Vec n=m->n[i],ap=sub(p,a);
            double den=dot(unit,n), num=-dot(ap,unit);
            if(fabs(num)>fabs(den)*g+EPS) continue;
            Hit *out=&m->result[i];
            if(fabs(den)<1e-12){
                double l=-g,r=g,wb=dot(ap,db),wc=dot(ap,dc),nb=dot(n,db),nc=dot(n,dc);
                if(clip(wb,nb,&l,&r)&&clip(wc,nc,&l,&r)&&clip(1-wb-wc,-nb-nc,&l,&r))
                    out->grazing=fmin(out->grazing,fmax(0,fmax(l,-r)));
                continue;
            }
            double t=num/den;
            if(fabs(t)>g) continue;
            Vec diff=add(ap,scale(n,t));
            double wb=dot(diff,db),wc=dot(diff,dc),wa=1-wb-wc;
            if(wa<-EPS||wb<-EPS||wc<-EPS) continue;
            double uv_x=col+wb+(half?0:wc), uv_y=row+wc+(half?wb:0);
            register_hit(out,t,uv_x,uv_y,face*den,ca*wa+cb*wb+cc*wc,chart,piece);
        }
    }
}

/* Components are recomputed by four-neighbor quad adjacency, independently
   of identifiers supplied by the predictor. Only complete quads count. */
int bridge_grid(Context *m,const Vec *xyz,const uint8_t *validity,const double *confidence,
                int height,int width,double pitch,int chart,int face,double *stats) {
    int ny=height-1,nx=width-1,count=ny*nx;
    int32_t *parts=malloc((size_t)count*sizeof(int32_t));
    if(!parts) return -1;
    const double limit=4*pitch*pitch;
    int initial=m->pieces;
    for(int y=0;y<ny;y++) for(int x=0;x<nx;x++){
        int id=y*nx+x,j=y*width+x;
        parts[id]=-1;
        if(!validity[j]||!validity[j+1]||!validity[j+width]||!validity[j+width+1])continue;
        Vec a=xyz[j],b=xyz[j+1],c=xyz[j+width+1],d=xyz[j+width];
        if(!(valid(a)&&valid(b)&&valid(c)&&valid(d)))continue;
        stats[0]++;
        Vec ab=sub(b,a),ad=sub(d,a),ac=sub(c,a),bc=sub(c,b),dc=sub(c,d);
        Vec n1=cross(ab,ac),n2=cross(ac,ad);
        if(sq(ab)>limit||sq(ad)>limit||sq(bc)>limit||sq(dc)>limit||
           sq(ac)>2*limit||sq(sub(b,d))>2*limit||sq(n1)<1.e-12||sq(n2)<1.e-12||dot(n1,n2)<=0)continue;
        stats[1]++;
        stats[2]+=0.5*(sqrt(sq(n1))+sqrt(sq(n2)));
        parts[id]=id;
        if(x>0 && parts[id-1]>=0)join(parts,id,id-1);
        if(y>0 && parts[id-nx]>=0)join(parts,id,id-nx);
    }
    /* Every root has lower or equal index. Flatten once, then remap roots. */
    for(int i=0;i<count;i++)if(parts[i]>=0)parts[i]=root(parts,i);
    if((int64_t)m->pieces+count>INT_MAX){free(parts);return -2;}
    for(int y=0;y<ny;y++) for(int x=0;x<nx;x++){
        int id=y*nx+x,j=y*width+x;
        if(parts[id]<0)continue;
        if(parts[id]==id)parts[id]=m->pieces++;
        else parts[id]=parts[parts[id]];
        Vec a=xyz[j],b=xyz[j+1],c=xyz[j+width+1],d=xyz[j+width];
        double wa=confidence?confidence[j]:NAN,wb=confidence?confidence[j+1]:NAN;
        double wc=confidence?confidence[j+width+1]:NAN,wd=confidence?confidence[j+width]:NAN;
        triangle(m,a,b,c,wa,wb,wc,x,y,0,chart,parts[id],face);
        triangle(m,a,c,d,wa,wc,wd,x,y,1,chart,parts[id],face);
    }
    stats[3]=m->pieces-initial;
    free(parts);
    return 0;
}

/* Continuous track of fully reached reference quads. A shared geometric
   contact alone does not connect disconnected material parameterizations. */
static inline int traversable(const Context *s,int i,int j,const double *pitch) {
    const Hit *a=s->result+i,*b=s->result+j;
    if(a->piece!=b->piece||a->chart<0||b->chart<0) return 0;
    Vec orig=sub(s->q[i],s->q[j]);
    double lim=16*fmax(1,sq(orig)),du=b->u-a->u,dv=b->v-a->v;
    double step=pitch[a->chart];
    if((du*du+dv*dv)*step*step>lim+EPS)return 0;
    Vec diff=add(orig,sub(scale(s->n[i],a->t),scale(s->n[j],b->t)));
    return sq(diff)<=lim+EPS;
}

int bridge_track(const Context *s,int h,int w,const int32_t *ids,
                 const uint8_t *live,const double *pitch,double *stats) {
    int nr=h-1,nc=w-1,m=nr*nc;
    int32_t *part=malloc((size_t)m*sizeof(int32_t));
    double *area=calloc((size_t)m,sizeof(double));
    uint8_t *sides=calloc((size_t)m,sizeof(uint8_t));
    if(!part||!area||!sides){free(part);free(area);free(sides);return -1;}
    for(int r=0;r<nr;r++)for(int c=0;c<nc;c++){
        int id=r*nc+c,idx=r*w+c;
        part[id]=-1;
        int a=ids[idx],b=ids[idx+1],d=ids[idx+w],f=ids[idx+w+1];
        if(a<0||b<0||d<0||f<0)continue;
        Vec ab=sub(s->q[b],s->q[a]),ad=sub(s->q[d],s->q[a]),af=sub(s->q[f],s->q[a]);
        double value=.5*(sqrt(sq(cross(ab,af)))+sqrt(sq(cross(af,ad))));
        if(!(value>0))continue;
        stats[0]+=value; stats[1]++;
        if(!live[a]||!live[b]||!live[d]||!live[f])continue;
        stats[2]+=value;
        if(!traversable(s,a,b,pitch)||!traversable(s,b,f,pitch)||
           !traversable(s,f,d,pitch)||!traversable(s,d,a,pitch))continue;
        stats[3]+=value; stats[4]++;
        part[id]=id;
        area[id]=value;
        sides[id]=((c<nc/8 + (nc%8>0))?1:0) | ((c>=nc-(nc/8 + (nc%8>0)))?2:0);
        if(c>0 && part[id-1]>=0)join(part,id,id-1);
        if(r>0 && part[id-nc]>=0)join(part,id,id-nc);
    }
    for(int i=0;i<m;i++)if(part[i]>=0){
        int j=root(part,i);
        if(j!=i){area[j]+=area[i];sides[j]|=sides[i];}
    }
    for(int i=0;i<m;i++)if(part[i]==i){
        stats[5]++;
        stats[6]=fmax(stats[6],area[i]);
        stats[7]+=area[i]*area[i];
        if(nc>=2 && sides[i]==3)stats[8]=fmax(stats[8],area[i]);
    }
    free(part);free(area);free(sides);
    return 0;
}
