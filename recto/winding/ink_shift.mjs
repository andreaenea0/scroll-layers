// MIT, Scroll Layers. All positions are in the same level-zero volume.
// Array order is row-major. The two UV axes of each chart may be unrelated.
const dot3 = (x, y, z, u, v, w) => x * u + y * v + z * w;

function checkGrid(g) {
    const {w, h, x, y, z, scale} = g;
    if (!Number.isInteger(w) || !Number.isInteger(h) || w < 2 || h < 2 ||
        ![x, y, z].every(a => a && a.length === w * h) ||
        scale.length !== 2 || !scale.every(v => Number.isFinite(v) && v > 0)) {
        throw Error("Need three equal coordinate planes and a positive XY scale");
    }
}

function valid(g, i) {
    const x = g.x[i], y = g.y[i], z = g.z[i];
    return x >= 0 && y >= 0 && z >= 0 && x + y + z > 0 && Number.isFinite(x + y + z);
}

function fullQuad(g, k) {
    return valid(g, k) && valid(g, k + 1) &&
           valid(g, k + g.w) && valid(g, k + g.w + 1);
}

function interp(a, k, w, u, v) {
    const top = a[k] + u * (a[k + 1] - a[k]);
    const bottom = a[k + w] + u * (a[k + w + 1] - a[k + w]);
    return top + v * (bottom - top);
}

// A complete quad is bilinear in u,v. Keep its three difference vectors.
function coefficients(a, k, w) {
    const base = a[k], du = a[k + 1] - base, dv = a[k + w] - base;
    return [base, du, dv, a[k + w + 1] - base - du - dv];
}

function quad(g, k, i, j, radius) {
    const {x, y, z, w} = g;
    const [x0, a, d, r] = coefficients(x, k, w);
    const [y0, b, e, s] = coefficients(y, k, w);
    const [z0, c, f, t] = coefficients(z, k, w);
    const range = p => [Math.min(p[k], p[k+1], p[k+w], p[k+w+1]) - radius,
                        Math.max(p[k], p[k+1], p[k+w], p[k+w+1]) + radius];
    const [lx, hx] = range(x), [ly, hy] = range(y), [lz, hz] = range(z);
    return {i, j, x0, y0, z0, a, b, c, d, e, f, r, s, t, lx, hx, ly, hy, lz, hz};
}

// Invert the two tangent coordinates by Gauss-Newton. Reject holes, boundary
// extrapolations and singular frames. Only accept projections inside this quad.
function project(q, x, y, z, best, hit) {
    if (x < q.lx || x > q.hx || y < q.ly || y > q.hy || z < q.lz || z > q.hz) return;
    let u = 0.5, v = 0.5;
    for (let it = 0; it < 7; it++) {
        const a = q.a + q.r * v, b = q.b + q.s * v, c = q.c + q.t * v;
        const d = q.d + q.r * u, e = q.e + q.s * u, f = q.f + q.t * u;
        const dx = x - q.x0 - a * u - q.d * v;
        const dy = y - q.y0 - b * u - q.e * v;
        const dz = z - q.z0 - c * u - q.f * v;
        const g11 = a*a + b*b + c*c, g12 = a*d + b*e + c*f, g22 = d*d + e*e + f*f;
        const det = g11*g22 - g12*g12;
        if (!(det > 1e-8 * g11 * g22)) return;
        const b1 = dot3(a,b,c,dx,dy,dz), b2 = dot3(d,e,f,dx,dy,dz);
        const du = (g22*b1 - g12*b2)/det, dv = (g11*b2 - g12*b1)/det;
        if (du*du + dv*dv < 1e-12) {
            if (u < -1e-6 || v < -1e-6 || u > 1.000001 || v > 1.000001) return;
            const cost = dx*dx + dy*dy + dz*dz;
            if (cost > best || cost >= hit.cost) return;
            const iw = 1 / Math.sqrt(det);
            hit.cost = cost;
            hit.u = q.i + Math.max(0, Math.min(1, u));
            hit.v = q.j + Math.max(0, Math.min(1, v));
            hit.nx = (b*f - c*e)*iw;
            hit.ny = (c*d - a*f)*iw;
            hit.nz = (a*e - b*d)*iw;
            hit.offset = hit.nx*dx + hit.ny*dy + hit.nz*dz;
            return;
        }
        u += du;
        v += dv;
        if (u < -1 || u > 2 || v < -1 || v > 2) return;
    }
}

function edgeOK(g, k, i, limit) {
    const a = g.x[i]-g.x[k], b = g.y[i]-g.y[k], c = g.z[i]-g.z[k];
    return a*a + b*b + c*c <= limit*limit;
}

function shapeOK(g, k) {
    const r = k + g.w;
    const dx = 2/g.scale[0], dy = 2/g.scale[1];
    return edgeOK(g,k,k+1,dx) && edgeOK(g,r,r+1,dx) &&
           edgeOK(g,k,r,dy) && edgeOK(g,k+1,r+1,dy);
}

function makeIndex(source, radius = 6, frame = null, axis = null) {
    checkGrid(source);
    if (!Number.isFinite(radius) || radius <= 0) throw Error("Need a positive radius");
    const bin = Math.max(4, radius, 0.75 / Math.max(...source.scale));
    const hash = (x, y, z) => (Math.floor(x/bin) * 65536 + Math.floor(y/bin)) * 65536 + Math.floor(z/bin);
    const cells = new Map(), {w, h} = source;
    let count = 0, rejected = 0, vote = 0;
    for (let y = 0; y + 1 < h; y++) for (let x = 0; x + 1 < w; x++) {
        const k = y*w + x;
        if (!fullQuad(source, k)) continue;
        if (frame && ((x+1)/source.scale[0] < frame.x+0.5 || x/source.scale[0] > frame.x+frame.w-0.5 ||
                      (y+1)/source.scale[1] < frame.y+0.5 || y/source.scale[1] > frame.y+frame.h-0.5)) continue;
        if (!shapeOK(source,k)) { rejected++; continue; }
        const q = quad(source, k, x, y, radius);
        if (axis) {
            const nx = q.b*q.f - q.c*q.e, ny = q.c*q.d - q.a*q.f;
            vote += Math.sign(nx*(q.x0-axis[0]) + ny*(q.y0-axis[1]));
        }
        const a = Math.floor(q.lx/bin), b = Math.floor(q.hx/bin);
        const c = Math.floor(q.ly/bin), d = Math.floor(q.hy/bin);
        const e = Math.floor(q.lz/bin), f = Math.floor(q.hz/bin);
        if ((b-a+1)*(d-c+1)*(f-e+1) > 2048) throw Error("Oversized source cell, check the scale and missing data");
        for (let i=a; i<=b; ++i) for (let j=c; j<=d; ++j) for (let l=e; l<=f; ++l) {
            const id = (i*65536 + j)*65536 + l;
            let nearby = cells.get(id);
            if (!nearby) cells.set(id, nearby = []);
            nearby.push(q);
        }
        count++;
    }
    const best = radius * radius;
    return {
        count, rejected, sign: vote < 0 ? -1 : 1,
        find(x, y, z, hit = {}) {
            hit.cost = Infinity;
            const list = cells.get(hash(x,y,z));
            if (list) for (const q of list) project(q, x, y, z, best, hit);
            return Number.isFinite(hit.cost) ? hit : null;
        }
    };
}

// The conventional rendered canvas has nodes at integer grid coordinates
// and samples at pixel centers. Origin is expressed in native canvas pixels.
function targetPixel(g, x, y, out) {
    const u = (x + 0.5) * g.scale[0], v = (y + 0.5) * g.scale[1];
    const i = Math.floor(u), j = Math.floor(v), w = g.w, k = j*w + i;
    if (i < 0 || j < 0 || i + 1 >= w || j + 1 >= g.h || !fullQuad(g,k)) return false;
    out.x = interp(g.x,k,w,u-i,v-j);
    out.y = interp(g.y,k,w,u-i,v-j);
    out.z = interp(g.z,k,w,u-i,v-j);
    return true;
}

function sourcePixel(hit, source, frame) {
    const x = hit.u / source.scale[0] - frame.x - 0.5;
    const y = hit.v / source.scale[1] - frame.y - 0.5;
    if (!(x >= 0 && y >= 0 && x < frame.w - 1 && y < frame.h - 1)) return false;
    const i = Math.floor(x), j = Math.floor(y);
    hit.k = j*frame.w + i;
    hit.fx = x - i;
    hit.fy = y - j;
    return true;
}

function sampleMap(plane, w, hit) {
    return interp(plane, hit.k, w, hit.fx, hit.fy);
}

function sampleDepth(planes, w, hit, first, depth) {
    const pos = Math.min(planes.length - 1, Math.max(0, depth - first));
    const k = Math.floor(pos);
    const a = sampleMap(planes[k], w, hit);
    if (pos === k) return a;
    return a + (pos-k)*(sampleMap(planes[k+1], w, hit) - a);
}

function materialize(g, pitch = g.scale.map(v => 1/v)) {
    // Match charts resampled to unit spacing before center sampling.
    checkGrid(g);
    const w = Math.floor((g.w - 1) * pitch[0] + 1e-6) + 1;
    const h = Math.floor((g.h - 1) * pitch[1] + 1e-6) + 1;
    const xyz = [g.x, g.y, g.z];
    const out = xyz.map(() => new Float32Array(w*h).fill(-1));
    for (let j = 0; j < h; j++) for (let i = 0; i < w; i++) {
        const u = Math.min(g.w-1, i / pitch[0]), v = Math.min(g.h-1, j / pitch[1]);
        const x = Math.min(g.w-2, Math.floor(u)), y = Math.min(g.h-2, Math.floor(v));
        const k = y*g.w + x, a = u-x, b = v-y;
        const weights = [(1-a)*(1-b), a*(1-b), (1-a)*b, a*b];
        const indices = [k,k+1,k+g.w,k+g.w+1];
        let support = 0;
        for (let t=0; t<4; ++t) {
            if (valid(g,indices[t])) support += weights[t];
            else weights[t] = 0;
        }
        if (support <= 0.999999) continue;
        for (let dim=0; dim<3; dim++) {
            let z = 0;
            for (let t=0; t<4; ++t) if (weights[t]) z += xyz[dim][indices[t]]*weights[t];
            out[dim][j*w+i] = z;
        }
    }
    return {w,h,x:out[0],y:out[1],z:out[2],scale:[1,1]};
}

// Axis XY only chooses the majority outward orientation of the source.
function walk(source, target, input, output, axis, radius, visit) {
    checkGrid(target);
    const index = makeIndex(source, radius, input, axis);
    const hit = {}, p = {};
    let support = 0, near = 0, overlap = 0;
    for (let y = 0; y < output.h; y++) for (let x = 0; x < output.w; x++) {
        if (!targetPixel(target, x+output.x, y+output.y, p)) continue;
        support++;
        if (!index.find(p.x, p.y, p.z, hit)) continue;
        near++;
        if (!sourcePixel(hit,source,input)) continue;
        overlap++;
        visit(x,y,hit,index.sign*hit.offset,p);
    }
    return {support, near, overlap, cells:index.count, rejected:index.rejected, sign:index.sign};
}

function preview(source,target,input,output,axis,planes,first,radius=6) {
    if (!planes.length || planes.some(a=>a.length!==input.w*input.h) ||
        !Number.isInteger(first)) throw Error("Incorrect source maps or depth");
    const length = output.w*output.h;
    const scores = new Float32Array(length).fill(NaN);
    const offset = new Float32Array(length).fill(NaN);
    const mask = new Uint8Array(length);
    const last = first + planes.length - 1;
    const census = walk(source,target,input,output,axis,radius,(x,y,hit,d)=>{
        const k=y*output.w+x;
        offset[k]=d;
        scores[k]=sampleDepth(planes,input.w,hit,first,d);
        mask[k]=d>=first && d<=last ? 255 : 127;
    });
    return {scores,offset,mask,census};
}

class Score {
    constructor() {
        this.n=0; this.base=0; this.preview=0; this.common=0;
        this.a=0; this.b=0; this.aa=0; this.bb=0; this.ab=0;
    }
    add(x,y) {
        this.n++;
        this.a+=x; this.b+=y; this.aa+=x*x; this.bb+=y*y; this.ab+=x*y;
        if (y >= 127.5) this.base++;
        if (x >= 127.5) this.preview++;
        if (x >= 127.5 && y >= 127.5) this.common++;
    }
    report() {
        const {n, a, b, aa, bb, ab, base, preview, common} = this;
        const den = n ? Math.sqrt(Math.max(0,aa-a*a/n)*Math.max(0,bb-b*b/n)) : 0;
        return {n, pearson:den ? (ab-a*b/n)/den : null,
                rmse:n ? Math.sqrt(Math.max(0,aa+bb-2*ab)/n)/255 : null,
                highTarget:base, highPreview:preview, both:common,
                dice:base+preview ? 2*common/(base+preview) : null};
    }
}

// Input probabilities on the 0..255 scale. The target map is read only here.
// Each group uses the same overlap for every estimator.
function evaluate(source,target,input,output,axis,planes,pair,reference,refWidth) {
    if (planes.length!==7 || ![...planes,pair].every(a=>a.length===input.w*input.h) ||
        refWidth<output.w || reference.length<refWidth*output.h) throw Error("Map size mismatch");
    const groups = new Map(), tiles = new Map();
    const names = ["shift","zero","pair","inverse","d-4","d-3","d-2","d-1","d1","d2"];
    function row(key,table) {
        let q = table.get(key);
        if (!q) table.set(key, q = names.map(()=>new Score()));
        return q;
    }
    const all = row("all",groups), values = new Float64Array(names.length);
    const add = (a,v) => { for(let i=0;i<values.length;i++) a[i].add(values[i],v); };
    const census = walk(source,target,input,output,axis,6,(x,y,hit,d)=>{
        const w=input.w;
        values[0]=sampleDepth(planes,w,hit,-4,d);
        values[1]=sampleMap(planes[4],w,hit);
        values[2]=sampleMap(pair,w,hit);
        values[3]=sampleDepth(planes,w,hit,-4,-d);
        for (let k=0;k<7;k++) if (k!==4)
            values[k<4?k+4:k+3]=sampleMap(planes[k],w,hit);
        const truth = reference[y*refWidth+x];
        add(all,truth);
        add(row(d < -4 || d > 2 ? "outside" : "bracketed",groups),truth);
        add(row(Math.abs(d)>=2 ? "far" : "near",groups),truth);
        add(row((y>>7)*65536+(x>>7),tiles),truth);
    });
    const results = {};
    for (const [k,v] of groups) {
        results[k] = Object.fromEntries(names.map((s,i)=>[s, v[i].report()]));
    }
    const blocks = {eligible:0, higherCorrelation:0, lowerRMSE:0, both:0};
    for (const v of tiles.values()) {
        const a=v[0].report(),b=v[1].report();
        if (a.n<4096 || a.pearson===null || b.pearson===null) continue;
        blocks.eligible++;
        const better=a.pearson>b.pearson, smaller=a.rmse<b.rmse;
        if (better) blocks.higherCorrelation++;
        if (smaller) blocks.lowerRMSE++;
        if (better && smaller) blocks.both++;
    }
    return {census,blocks,results};
}

export {makeIndex, materialize, targetPixel, sampleMap, sampleDepth, walk, preview, evaluate};
