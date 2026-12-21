// SPDX-License-Identifier: MIT
// Native byte CT to surface geometry. All array coordinates are in Z,Y,X order.
const clip = (x,lo,hi) => Math.min(hi,Math.max(lo,x));

function orient(a, seed) {
    // Sum outer products of gradients in the 15-cubed seed neighborhood.
    if (!(a instanceof Uint8Array) || a.length!==128**3 ||
        !Array.isArray(seed) || seed.length!==3 ||
        !seed.every(v=>Number.isInteger(v) && v>=7 && v<=120)) {
        throw Error("Use a native 128³ byte cube with a seven-voxel seed margin");
    }
    const p0=seed[0]*16384+seed[1]*128+seed[2];
    let A=0,B=0,C=0,D=0,E=0,F=0;
    for (let z=-7;z<=7;z++) for (let y=-7;y<=7;y++) for (let x=-7;x<=7;x++) {
        const p=p0+z*16384+y*128+x;
        const u=(a[p+(z<7?16384:0)]-a[p-(z> -7?16384:0)])*(Math.abs(z)===7?1:0.5);
        const v=(a[p+(y<7?128:0)]-a[p-(y> -7?128:0)])*(Math.abs(y)===7?1:0.5);
        const w=(a[p+(x<7?1:0)]-a[p-(x> -7?1:0)])*(Math.abs(x)===7?1:0.5);
        A+=u*u; B+=u*v; C+=u*w; D+=v*v; E+=v*w; F+=w*w;
    }
    let best=-1,n;
    // Multiple initial vectors avoid an orthogonal starting direction.
    for (let j=0;j<3;j++) {
        let u=+(j===0),v=+(j===1),w=+(j===2),m=0;
        for (let k=0;k<64;k++) {
            const a=A*u+B*v+C*w,b=B*u+D*v+E*w,c=C*u+E*v+F*w;
            m=Math.sqrt(a*a+b*b+c*c);
            if (!m) break;
            u=a/m; v=b/m; w=c/m;
        }
        if (m>best) { n=[u,v,w]; best=m; }
    }
    if (!best) throw Error("No contrast around seed");
    const sizes=n.map(Math.abs),axis=sizes.indexOf(Math.max(...sizes));
    const axes=[0,1,2];
    axes[1]=axis; axes[axis]=1;
    const offsets=axes.map(i=>seed[i]);
    const step=axes.map(i=>[16384,128,1][i]);
    const slope=[-n[axes[0]]/n[axis],-n[axes[2]]/n[axis]];
    const aligned=new Uint8Array(128**3);
    for(let i=0,k=0;i<128;i++) for(let j=0;j<128;j++) {
        for(let l=0,q=i*step[0]+j*step[1];l<128;l++,q+=step[2]) aligned[k++]=a[q];
    }
    return {aligned,axes,offsets,slope,strength:best/(A+D+F)};
}

function kernel(sigma) {
    const radius=Math.floor(sigma*4+0.5), w=new Float64Array(radius+1);
    let sum=0;
    for(let i=0;i<=radius;i++){
        w[i]=Math.exp(-0.5*(i/sigma)**2);
        sum+=i?2*w[i]:w[i];
    }
    for(let i=0;i<=radius;i++) w[i]/=sum;
    return w;
}

function filterAt(a,n,stride,sigma,phase=0,pitch=1) {
    // Symmetric Gaussian, half-sample reflection. Retain the requested phase.
    const weight=kernel(sigma),r=weight.length-1;
    const count=Math.floor((n-1-phase)/pitch)+1;
    const out=new Float32Array(a.length/n*count);
    const left=new Int32Array(count*r), right=new Int32Array(count*r);
    const reflect=i=>i<0?-1-i:i>=n?2*n-1-i:i;
    for(let j=0;j<count;j++){
        const i=phase+j*pitch;
        for(let k=1;k<=r;k++) {
            left[j*r+k-1]=reflect(i-k)*stride;
            right[j*r+k-1]=reflect(i+k)*stride;
        }
    }
    for(let p=0,q=0;p<a.length;p+=n*stride) for(let j=0;j<count;j++){
        const b=p+(phase+j*pitch)*stride;
        if(stride>=16) {
            for(let u=0;u<stride;u++) out[q+u]=weight[0]*a[b+u];
            for(let k=1;k<=r;k++){
                const v=p+left[j*r+k-1],w=p+right[j*r+k-1],f=weight[k];
                for(let u=0;u<stride;u++)out[q+u]+=f*(a[v+u]+a[w+u]);
            }
            q+=stride;
        } else {
            for(let u=0;u<stride;u++) {
                let v=weight[0]*a[b+u];
                for(let k=1;k<=r;k++)v+=weight[k]*(a[p+u+left[j*r+k-1]]+a[p+u+right[j*r+k-1]]);
                out[q++]=v;
            }
        }
    }
    return out;
}

function smoothed(v,sz,sy,sx) {
    return filterAt(filterAt(filterAt(v,128,16384,sz),128,128,sy),128,1,sx);
}

function gridGeometry(data,axes,offsets,az,ax,dz,dx,nz,nx,sampleZ=1) {
    const h=Math.floor((nz-1)/sampleZ)+1,w=nx;
    const g={x:new Float32Array(w*h),y:new Float32Array(w*h),z:new Float32Array(w*h),
             scale:[1/dx,1/(dz*sampleZ)],w,h,axes,seed:offsets};
    const p=[g.z,g.y,g.x];
    for(let i=0,k=0;i<h;i++)for(let j=0;j<w;j++,k++){
        p[axes[0]][k]=az+i*dz*sampleZ;
        p[axes[1]][k]=data[i*sampleZ*nx+j];
        p[axes[2]][k]=ax+j*dx;
    }
    return g;
}

function makePlane(ctx,dz=4,dx=4) {
    const {axes,offsets,slope}=ctx;
    const [z,y,x]=offsets,az=z%dz,ax=x%dx,nz=Math.floor(128/dz),nx=Math.floor(128/dx);
    const a=Float32Array.from({length:nz*nx},(_,k)=>clip(y+(az+Math.floor(k/nx)*dz-z)*slope[0]+(ax+k%nx*dx-x)*slope[1],0,127));
    return gridGeometry(a,axes,offsets,az,ax,dz,dx,nz,nx);
}

function slopes(ctx,sigma=5.5) {
    // Smooth only at the two-voxel sample locations, then gather a local
    // normal field. The positive denominator makes the fitted slopes finite.
    const [z,y,x]=ctx.offsets,sz=z%2,sx=x%2;
    const a=filterAt(filterAt(filterAt(ctx.aligned,128,1,1.22,sx,2),128,8192,1.22,sz,2),128,64,1.22,0,2);
    const dz=new Float32Array(64**3),dy=new Float32Array(64**3),dx=new Float32Array(64**3);
    for(let i=0;i<a.length;i++){
        const s=i>>12,t=(i>>6)&63,u=i&63;
        const p=(a[i+(s<63?4096:0)]-a[i-(s?4096:0)])*(s===0||s===63?0.5:0.25);
        const q=(a[i+(t<63?64:0)]-a[i-(t?64:0)])*(t===0||t===63?0.5:0.25);
        const r=(a[i+(u<63?1:0)]-a[i-(u?1:0)])*(u===0||u===63?0.5:0.25);
        dz[i]=p*q; dy[i]=q*q; dx[i]=r*q;
    }
    const pool=a=>filterAt(filterAt(filterAt(a,64,4096,sigma),64,64,sigma),64,1,sigma);
    const p=pool(dz),q=pool(dy),r=pool(dx);
    for(let i=0;i<a.length;i++){
        const f=q[i]+2;
        const d=Math.max(f,0.31*Math.sqrt(p[i]*p[i]+r[i]*r[i]+f*f));
        p[i]/=-d; r[i]/=-d;
    }
    return {p,r};
}

function cosineFit(curvature=0.6) {
    // Minimize squared edge residuals plus a squared Laplacian penalty,
    // with natural boundary conditions on the four sides of a square.
    const cos=new Float64Array(4096), inv=new Float64Array(4096);
    const gain=new Float64Array(4096), freq=new Float64Array(64);
    for(let i=0;i<64;i++) {
        freq[i]=2-2*Math.cos(Math.PI*i/64);
        for(let j=0;j<64;j++){
            const t=Math.cos(Math.PI*(j+0.5)*i/64)*Math.sqrt((i?2:1)/64);
            cos[i*64+j]=t;
            inv[j*64+i]=t;
        }
    }
    for(let i=1;i<4096;i++){
        const v=freq[i>>6]+freq[i&63];
        gain[i]=1/(v+curvature*v*v);
    }
    const temp=new Float64Array(4096);
    function pass(a,b,m) {
        for(let y=0;y<4096;y+=64)for(let k=0;k<64;k++){
            let v=0;
            for(let x=0;x<64;x++)v+=a[y+x]*m[k*64+x];
            b[k*64+(y>>6)]=v;
        }
    }
    return rhs=>{
        pass(rhs,temp,cos);
        pass(temp,rhs,cos);
        for(let k=0;k<4096;k++)rhs[k]*=gain[k];
        pass(rhs,temp,inv);
        pass(temp,rhs,inv);
    };
}

function integrate(ctx, field, iterations=12) {
    const {offsets,slope}=ctx,[z,y,x]=offsets;
    const r0=z>>1,c0=x>>1,anchor=r0*64+c0;
    const fit=cosineFit();
    const a=Float64Array.from({length:4096},(_,k)=>y+2*((k>>6)-r0)*slope[0]+2*((k&63)-c0)*slope[1]);
    const p=new Float64Array(4096),q=new Float64Array(4096),rhs=new Float64Array(4096);
    for(let iter=0;iter<iterations;iter++) {
        for(let k=0;k<4096;k++){
            const f=clip(a[k]*0.5,0,63),i=Math.min(62,Math.floor(f)),d=f-i;
            const b=(k>>6)*4096+i*64+(k&63);
            p[k]=(1-d)*field.p[b]+d*field.p[b+64];
            q[k]=(1-d)*field.r[b]+d*field.r[b+64];
        }
        rhs.fill(0);
        for(let k=0;k<4096;k++){
            if(k>=64){
                const e=a[k]-a[k-64],v=e+clip(p[k]+p[k-64]-e,-3.4,3.4);
                rhs[k]+=v; rhs[k-64]-=v;
            }
            if(k&63){
                const e=a[k]-a[k-1],v=e+clip(q[k]+q[k-1]-e,-3.4,3.4);
                rhs[k]+=v; rhs[k-1]-=v;
            }
        }
        fit(rhs);
        const shift=y-rhs[anchor];
        for(let k=0;k<4096;k++)a[k]+=0.66*(rhs[k]+shift-a[k]);
    }
    return a;
}

function envelope(a,limit) {
    for(const step of [1,64]) {
        for(let i=0;i<64;i++){
            const start=step===1 ? i*64 : i;
            for(let p=start+step;p<=start+63*step;p+=step)a[p]=Math.min(a[p],a[p-step]+limit);
            for(let p=start+62*step;p>=start;p-=step)a[p]=Math.min(a[p],a[p+step]+limit);
        }
    }
}

function bound(a,offsets) {
    const [z,y,x]=offsets,limit=2.22;
    const up=new Float64Array(a.length),down=new Float64Array(a.length);
    for(let k=0;k<a.length;k++){
        const range=limit*(Math.abs((k>>6)-(z>>1))+Math.abs((k&63)-(x>>1)));
        up[k]=clip(a[k],y-range,y+range); down[k]=-up[k];
    }
    envelope(up,limit);envelope(down,limit);
    for(let k=0;k<a.length;k++)up[k]=clip((up[k]-down[k])*0.5,0,127);
    up[(z>>1)*64+(x>>1)]=y;
    return up;
}

function build(ctx,a) {
    const [z,y,x]=ctx.offsets;
    const data=new Float32Array(1024);
    for(let i=0;i<32;i++) for(let j=0;j<32;j++) {
        data[i*32+j]=a[(i*2+((z>>1)%2))*64+j*2+((x>>1)%2)];
    }
    return gridGeometry(data,ctx.axes,ctx.offsets,z%4,x%4,4,4,32,32);
}

function refine(ctx, a) {
    // Match the material profile in units normal to the tangent plane.
    const [z,y,x]=ctx.offsets, ci=z>>1,cj=x>>1;
    const profile=new Float32Array(4096*29), height=new Float32Array(4096);
    const line=new Float32Array(128), lut=kernel(1);
    for(let i=0;i<64;i++) for(let j=0;j<64;j++){
        const k=i*64+j;
        const u=(a[i<63?k+64:k]-a[i?k-64:k])*(i===0||i===63?0.5:0.25);
        const v=(a[j<63?k+1:k]-a[j?k-1:k])*(j===0||j===63?0.5:0.25);
        height[k]=Math.min(2.1,Math.sqrt(1+u*u+v*v));
        const base=(i*2+(z&1))*16384+j*2+(x&1);
        for(let l=0;l<128;l++) {
            let b=lut[0]*ctx.aligned[base+l*128];
            for(let t=1;t<=4;t++){
                const y0=l<t?t-1-l:l-t,y1=l+t>=128?255-l-t:l+t;
                b+=lut[t]*(ctx.aligned[base+y0*128]+ctx.aligned[base+y1*128]);
            }
            line[l]=b;
        }
        for(let t=0;t<29;t++){
            const l=clip(a[k]+(t-14)*height[k],0,127),b=Math.floor(l);
            profile[k*29+t]=line[b]+(l-b)*(line[Math.min(127,b+1)]-line[b]);
        }
    }
    const ref=new Float64Array(13);
    let sum=0;
    for(let i=0;i<64;i++) for(let j=0;j<64;j++){
        const f=Math.exp(-((i-ci)**2+(j-cj)**2)/18);
        for(let l=0;l<13;l++) ref[l]+=f*profile[(i*64+j)*29+l+8];
        sum+=f;
    }
    const mean=ref.reduce((s,v)=>s+v,0)/13/sum;
    let q=0;
    for(let l=0;l<13;l++){ref[l]=ref[l]/sum-mean;q+=ref[l]*ref[l];}
    for(let l=0;l<13;l++)ref[l]/=Math.sqrt(q+1e-8);
    const sign=ref[0]+ref[1]+ref[2]+ref[3] < ref[9]+ref[10]+ref[11]+ref[12] ? 1 : -1;
    const cost=new Float32Array(4096*13);
    for(let k=0;k<4096;k++) for(let t=0;t<13;t++){
        const first=k*29+t+2,center=first+6;
        let s=0,r=0,d=0;
        for(let l=0;l<13;l++){
            const v=profile[first+l];
            s+=v;r+=v*v;d+=v*ref[l];
        }
        const contrast=(profile[center+sign*2]-profile[center-sign*4])/32;
        const corr=0.35*d/Math.sqrt(Math.max(0,r/13-(s/13)**2)+25);
        cost[k*13+t]=1.5*(contrast+corr);
    }
    const smooth=filterAt(filterAt(filterAt(cost,64,64*13,4),64,13,4),13,1,0.6);
    const out=new Float64Array(4096);
    for(let k=0;k<4096;k++){
        let v=0,w=0;
        for(let l=-6;l<=6;l++){
            const f=Math.exp(smooth[k*13+6+l]-0.5*(l/2.5)**2);
            v+=f*l; w+=f;
        }
        const r2=((k>>6)-ci)**2+((k&63)-cj)**2;
        out[k]=a[k]+height[k]*v/w*(1-Math.exp(-r2/12));
    }
    return out;
}

function traceContext(ctx) {
    const field=slopes(ctx);
    const height=integrate(ctx,field);
    const corrected=refine(ctx,height);
    return build(ctx,bound(corrected,ctx.offsets));
}

function trace(ct,seed) {
    return traceContext(orient(ct,seed));
}

function parseCube(a) {
    if (a.dtype!=="|u1" || a.shape.join(",")!=="128,128,128" || a.data.length!==128**3) {
        throw Error("Need a 128 × 128 × 128 uint8 CT in Z,Y,X order");
    }
    return a.data;
}

function readOrigin(a) {
    if (!["<i8","<i4"].includes(a.dtype) || a.shape.join(",")!=="3") throw Error("Bad origin");
    const v=new DataView(a.data.buffer,a.data.byteOffset,a.data.length);
    return [0,1,2].map(i=>a.dtype==="<i8"?Number(v.getBigInt64(8*i,true)):v.getInt32(4*i,true));
}

function zipMembers(a) {
    const d = new DataView(a.buffer,a.byteOffset,a.byteLength);
    const u16 = i => d.getUint16(i,true);
    const u32 = i => d.getUint32(i,true);
    const out = new Map();
    for (let k=0;k+30<=a.length && u32(k)===0x04034b50;) {
        const flags=u16(k+6), method=u16(k+8), crc=u32(k+14);
        if ((flags & 9) || ![0,8].includes(method)) throw Error("Need a stored or deflate NPZ");
        let length=u32(k+18), size=u32(k+22);
        const names=u16(k+26), extra=u16(k+28), p=k+30+names;
        if (names>300) throw Error("Unexpected ZIP path");
        const filename=String.fromCharCode(...a.subarray(k+30,p));
        if (length===4294967295 && size===4294967295 && extra>=20 && u16(p)===1) {
            size=Number(d.getBigUint64(p+4,true));
            length=Number(d.getBigUint64(p+12,true));
        }
        const start=p+extra;
        if (!size || !length || size>33554432 || start+length>a.length ||
            out.has(filename) || out.size>=64) throw Error("Inconsistent NPZ member");
        out.set(filename,{method,bytes:a.subarray(start,start+length),size,crc});
        k=start+length;
    }
    return out;
}

function readNpy(a) {
    if (a[0]!==147 || String.fromCharCode(...a.subarray(1,6))!=="NUMPY") throw Error("Expected NPY");
    const d=new DataView(a.buffer,a.byteOffset,a.byteLength);
    const p=a[6]===1 ? 10 : 12;
    const n=p===10 ? d.getUint16(8,true) : d.getUint32(8,true);
    if (n>8192 || n+p>a.length) throw Error("Invalid NPY header");
    const header=String.fromCharCode(...a.subarray(p,p+n));
    const dtype=header.match(/['"]descr['"]\s*:\s*['"]([^'"]+)['"]/);
    const shape=header.match(/['"]shape['"]\s*:\s*\(([\d,\s]*)\)/);
    if (!dtype || !shape || !/['"]fortran_order['"]\s*:\s*False/.test(header)) {
        throw Error("Expected a C-order numeric NPY array");
    }
    const dims=shape[1].split(",").map(s=>s.trim()).filter(Boolean).map(Number);
    const data=a.subarray(p+n);
    return {shape:dims,dtype:dtype[1],data};
}

function checksum(a) {
    const table=new Uint32Array(256);
    for(let i=0;i<256;i++){
        let n=i;
        for(let j=0;j<8;j++) n=(n>>>1)^((n&1)?0xedb88320:0);
        table[i]=n;
    }
    let crc=0xffffffff;
    for(let i=0;i<a.length;i++)crc=table[(a[i]^crc)&255]^(crc>>>8);
    return (~crc)>>>0;
}

function unpack(member,inflate) {
    if (!member) throw Error("Missing NPY member");
    const a=member.method===0 ? member.bytes : inflate(member.bytes,member.size);
    if (a.byteLength!==member.size || checksum(a)!==member.crc) throw Error("Bad NPZ checksum");
    return readNpy(a);
}

export { orient, clip, smoothed, filterAt, traceContext, trace, makePlane, gridGeometry, bound, zipMembers, unpack, parseCube, readOrigin, readNpy, checksum };
