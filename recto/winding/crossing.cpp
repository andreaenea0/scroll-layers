// Intersect a bracket ray with the same two triangles per quad as the scorer.
// Positions are in PHerc. 139 level-zero coordinates. The grid indexes 64^3 bins.
#include <algorithm>
#include <cmath>
#include <limits>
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

template<class Fn>
static void bins(Vec a,Vec b,Vec c,Vec d,Fn fn){
    auto lower=[](double x,double y,double z,double w){
        return int(std::floor((std::min({x,y,z,w})-.01)/64.));};
    auto upper=[](double x,double y,double z,double w){
        return int(std::floor((std::max({x,y,z,w})+.01)/64.));};
    int xmax=upper(a.x,b.x,c.x,d.x);
    int ymax=upper(a.y,b.y,c.y,d.y);
    int zmax=upper(a.z,b.z,c.z,d.z);
    for(int z=lower(a.z,b.z,c.z,d.z); z<=zmax; ++z)
    for(int y=lower(a.y,b.y,c.y,d.y); y<=ymax; ++y)
    for(int x=lower(a.x,b.x,c.x,d.x); x<=xmax; ++x)
        fn(((z*512)+y)*512+x);
}

static void test(Vec a,Vec b,Vec c,Vec p,Vec d,double span,double &best){
    Vec u=b-a,v=c-a,s=p-a;
    Vec h=d.cross(v),k=s.cross(u);
    double det=u.dot(h);
    if(std::abs(det)<1.e-10)return;
    double x=s.dot(h)/det,y=d.dot(k)/det;
    // Allow roundoff at shared edges and vertices of float32 meshes.
    if(x<-1.e-4 || y<-1.e-4 || x+y>1.0001)return;
    double t=v.dot(k)/det;
    if(t<-.01||t>span+.01)return;
    if(std::abs(t-.5*span)<std::abs(best-.5*span))best=t;
}

extern "C" int crossings(int n,const Vec *p,const Vec *d,const double *span,
                         const Vec *q,int height,int width,double *depth){
    try {
        std::unordered_map<int,std::vector<int>> lut;
        for(int i=0;i<height-1;++i)for(int j=0;j<width-1;++j){
            int index=i*width+j;
            const Vec *a=q+index;
            Vec b=a[width],c=a[width+1],e=a[1];
            if(!(a->good()&&b.good()&&c.good()&&e.good()))continue;
            bins(*a,b,c,e,[&](int k){lut[k].push_back(index);});
        }
        for(int i=0;i<n;++i){
            Vec end=p[i]+d[i]*span[i];
            double t=std::numeric_limits<double>::infinity();
            bins(p[i],p[i],end,end,[&](int k){
                auto found=lut.find(k);
                if(found==lut.end())return;
                for(int index:found->second){
                    const Vec *a=q+index;
                    Vec b=a[width],c=a[width+1],e=a[1];
                    test(*a,b,c,p[i],d[i],span[i],t);
                    test(*a,c,e,p[i],d[i],span[i],t);
                }
            });
            depth[i]=t;
        }
        return 0;
    } catch(...) {return 1;}
}
