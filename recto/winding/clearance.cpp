// Minimum distance to triangles from all complete TIFXYZ quads.
#include <vector>

#include <cstddef>
#include <cmath>
#include <algorithm>


struct V { double x,y,z;
  double axis(int k) const {return k==0?x:k==1?y:z;}
  V operator-(V b) const {return {x-b.x,y-b.y,z-b.z};}
  V operator+(V b) const {return {x+b.x,y+b.y,z+b.z};}
  V operator*(double k) const {return {x*k,y*k,z*k};}
  double dot(V b) const {return x*b.x+y*b.y+z*b.z;}
  double norm2() const {return dot(*this);}
};
static V segment(V u,V v) {
    V a=v-u;
    return u+a*std::clamp(-u.dot(a)/std::max(1e-18,a.norm2()),0.,1.);
}
static V triangle(V a,V b,V c) {
    V u=b-a,v=c-a;
    double uu=u.norm2(),vv=v.norm2(),uv=u.dot(v),ua=u.dot(a),va=v.dot(a);
    double d=uu*vv-uv*uv, x=uv*va-vv*ua, y=uv*ua-uu*va;
    if(d>1e-14 && x>=0. && y>=0. && x+y<=d) return a+u*(x/d)+v*(y/d);
    V p=segment(a,b), q=segment(b,c), t=segment(c,a);
    V best=(p.norm2()<=q.norm2()?p:q);
    return t.norm2()<best.norm2()?t:best;
}
struct Tri {
    V a,b,c;
    V sum() const { return a+b+c; }
    double dist2(V p) const { return triangle(a-p,b-p,c-p).norm2(); }
};
struct Node {
    V lo,hi;
    int start,end,left=-1,right=-1;
    double bound2(V p) const {
        double d=0.;
        for(int k=0;k<3;++k){
            double x=p.axis(k);
            double off=x-std::clamp(x,lo.axis(k),hi.axis(k));
            d+=off*off;
        }
        return d;
    }
};
class Surface {
    std::vector<Tri> tris;
    std::vector<Node> nodes;
    int build(int begin,int end) {
        V lo=tris[begin].a,hi=lo;
        for(int i=begin;i<end;++i){
            const auto &t=tris[i];
            for(V p:{t.a,t.b,t.c}){
                lo={std::min(lo.x,p.x),std::min(lo.y,p.y),std::min(lo.z,p.z)};
                hi={std::max(hi.x,p.x),std::max(hi.y,p.y),std::max(hi.z,p.z)};
            }
        }
        int j=int(nodes.size());
        nodes.push_back({lo,hi,begin,end});
        if(end-begin>8){
            V spread=hi-lo;
            int k=spread.y>spread.x?1:0;
            if(spread.z>spread.axis(k)) k=2;
            int mid=begin+(end-begin)/2;
            std::nth_element(tris.begin()+begin,tris.begin()+mid,tris.begin()+end,
                [k](const Tri &a,const Tri &b){return a.sum().axis(k)<b.sum().axis(k);});
            int left=build(begin,mid),right=build(mid,end);
            nodes[j].left=left;
            nodes[j].right=right;
        }
        return j;
    }
    void visit(int j,V p,double &best) const {
        const Node &n=nodes[j];
        if(n.left<0){
            for(int i=n.start;i<n.end;++i) best=std::min(best,tris[i].dist2(p));
            return;
        }
        int a=n.left,b=n.right;
        double da=nodes[a].bound2(p),db=nodes[b].bound2(p);
        if(da>db){std::swap(a,b); std::swap(da,db);}
        if(da<best) visit(a,p,best);
        if(db<best) visit(b,p,best);
    }
public:
    Surface(const Tri* p,int n):tris(p,p+n) {
        if(n) build(0,n);
    }
    double capped(V p,double d) const{
        double best=d*d;
        if(!nodes.empty())visit(0,p,best);
        return std::sqrt(best);
    }
};
static_assert(sizeof(Tri)==9*sizeof(double));
extern "C" int capped_distance(int n,const V *p,const Tri*ref,int nt,double cap,double*answer){
    try{
        Surface surface(ref,nt);
        #pragma omp parallel for schedule(dynamic,4096) num_threads(3)
        for(int i=0;i<n;++i)answer[i]=surface.capped(p[i],cap);
        return 0;
    } catch(...) {return 1;}
}
