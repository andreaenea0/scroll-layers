// Collect all interior patch crossings on fixed flank rays in native XYZ.
// The lookup grid bounds the search only. Hits use actual triangle intersections.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <unordered_map>
#include <vector>

struct Vec {
    double x,y,z;
    Vec operator-(Vec b) const {return {x-b.x,y-b.y,z-b.z};}
    Vec operator+(Vec b) const {return {x+b.x,y+b.y,z+b.z};}
    Vec operator*(double k) const {return {x*k,y*k,z*k};}
    double dot(Vec b) const {return x*b.x+y*b.y+z*b.z;}
    Vec cross(Vec b) const {return {y*b.z-z*b.y,z*b.x-x*b.z,x*b.y-y*b.x};}
    bool good() const {return x>0&&y>0&&z>0;}
};
static_assert(sizeof(Vec)==3*sizeof(double));


using Key=std::int64_t;
struct Hit {double depth, cosine; int ray, face;};
struct Segment {Vec start, direction; double length;};

template<class F>
void bins(Vec a, Vec b, Vec c, Vec d, F func) {
    auto lo=[](double x,double y,double z,double w) {
        return int(std::floor((std::min({x,y,z,w})-.01)/16.));};
    auto hi=[](double x,double y,double z,double w) {
        return int(std::floor((std::max({x,y,z,w})+.01)/16.));};
    int X=hi(a.x,b.x,c.x,d.x), Y=hi(a.y,b.y,c.y,d.y), Z=hi(a.z,b.z,c.z,d.z);
    for(int z=lo(a.z,b.z,c.z,d.z); z<=Z; ++z)
    for(int y=lo(a.y,b.y,c.y,d.y); y<=Y; ++y)
    for(int x=lo(a.x,b.x,c.x,d.x); x<=X; ++x)
        func((Key(z)*65536+y)*65536+x);
}

struct Rays {
    std::vector<Segment> lines;
    std::unordered_map<Key,std::vector<int>> map;
    std::vector<Hit> hits;
    Rays(int n,const Vec *p,const Vec *d,const double *t) {
        for(int j=0;j<n;++j) {
            Vec a=p[j], b=a+d[j]*t[j];
            lines.push_back({a,d[j],t[j]});
            bins(a,b,a,b,[&](Key key){ map[key].push_back(j); });
        }
    }

    void triangle(Vec a,Vec b,Vec c,int ray,int face) {
        auto &s=lines[ray];
        Vec u=b-a,v=c-a,h=s.start-a;
        Vec normal=u.cross(v);
        double length=std::sqrt(normal.dot(normal));
        double den=normal.dot(s.direction);
        if (length<1.e-9||std::abs(den)<1.e-9) return;
        double depth=-normal.dot(h)/den;
        if(depth<0. || depth>s.length) return;
        Vec offset=h+s.direction*depth;
        double x=offset.cross(v).dot(normal)/(length*length);
        double y=u.cross(offset).dot(normal)/(length*length);
        if(x< -1.e-7||y< -1.e-7||x+y>1.0000001) return;
        hits.push_back({depth,den/length,ray,face});
    }
    void read(int rows,int cols,const Vec *v) {
        hits.clear();
        std::vector<int> seen(lines.size(),-1);
        auto edge=[](Vec x,Vec y) { Vec d=x-y; return d.dot(d)<36.; };
        for(int i=0;i<rows-1;++i) for(int j=0;j<cols-1;++j) {
            int k=i*cols+j;
            Vec a=v[k],b=v[k+cols],c=v[k+cols+1],d=v[k+1];
            if(!(a.good()&&b.good()&&c.good()&&d.good()))continue;
            // The six-voxel pitch check applies to reference patches only.
#ifndef MEASURE_OUTPUT_MESH
            if(!(edge(a,b)&&edge(b,c)&&edge(c,d)&&edge(d,a)))continue;
#endif
            bins(a,b,c,d,[&](Key key){
                auto it=map.find(key);
                if(it==map.end())return;
                for(int ray:it->second){
                    if(seen[ray]==k)continue;
                    seen[ray]=k;
                    triangle(a,b,c,ray,k*2);
                    triangle(a,c,d,ray,k*2+1);
                }
            });
        }
    }
};

extern "C" Rays *create_rays(int n,const Vec *p,const Vec *d,const double *t){
    try {return new Rays(n,p,d,t);} catch(...){return nullptr;}
}
extern "C" void drop_rays(Rays *p){delete p;}
extern "C" int measure_patch(Rays *p,int h,int w,const Vec *q,Hit **data){
    try{p->read(h,w,q);*data=p->hits.data();return int(p->hits.size());}
    catch(...){return -1;}
}
