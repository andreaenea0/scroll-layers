// SPDX-License-Identifier: MIT
// Additional user marks in a fixed projected grid. The coordinate along
// the depth axis is not used to rank proposed locations.
function position(g,p) {
    const data=[g.z,g.y,g.x];
    const a=g.axes,r=(p[a[0]]-data[a[0]][0])/4,c=(p[a[2]]-data[a[2]][0])/4;
    if (r<0 || c<0 || r>31 || c>31) return null;
    const i=Math.min(30,Math.floor(r)),j=Math.min(30,Math.floor(c));
    const u=r-i,v=c-j,k=i*32+j;
    return {r,c,indices:[k,k+(u>=v?32:1),k+33],weights:[1-Math.max(u,v),Math.abs(u-v),Math.min(u,v)]};
}
function atMark(values,p) {
    const {indices:i,weights:w}=p;
    return values[i[0]]*w[0]+values[i[1]]*w[1]+values[i[2]]*w[2];
}
function surfaceAt(g,p) {
    const v=position(g,p);
    return v ? atMark([g.z,g.y,g.x][g.axes[1]],v) : NaN;
}

function solve(a,b) {
    // Pivot the small dense system of point constraints.
    const n=b.length;
    for(let i=0;i<n;i++) {
        let p=i;
        for(let j=i+1;j<n;j++)if(Math.abs(a[j][i])>Math.abs(a[p][i]))p=j;
        if(Math.abs(a[p][i])<1e-8)throw Error("Marks coincide in the projection. Choose a different site.");
        if(p!==i){[b[p],b[i]]=[b[i],b[p]];[a[p],a[i]]=[a[i],a[p]];}
        const s=a[i][i];
        for(let j=i;j<n;j++)a[i][j]/=s;
        b[i]/=s;
        for(let j=0;j<n;j++)if(j!==i) {
            const q=a[j][i];
            for(let k=i;k<n;k++)a[j][k]-=q*a[i][k];
            b[j]-=q*b[i];
        }
    }
    return b;
}

function correct(g,marks) {
    if(marks.length<2)return g;
    const axis=g.axes[1],key="zyx"[axis],raw=g[key];
    const poses=marks.map(p=>position(g,p));
    if(poses.some(p=>!p))throw Error("The mark falls outside the projected patch");
    // Interpolate depth residuals with a Gaussian covariance
    // of width 14 voxels to limit the reach of a wrong click. Use the actual triangle
    // weights at the click, not a snap to the nearest vertex.
    const rows=poses.map(p=>{
        const values=new Float64Array(1024);
        for(let k=0;k<1024;k++){
            let sum=0;
            for(let t=0;t<3;t++){
                const v=p.indices[t];
                if(!p.weights[t])continue;
                const d=Math.hypot((k>>5)-(v>>5),(k&31)-(v&31));
                sum+=p.weights[t]*Math.exp(-0.5*(d/3.5)**2);
            }
            values[k]=sum;
        }
        return values;
    });
    const matrix=poses.map(p=>rows.map(v=>atMark(v,p)));
    const residual=poses.map((p,i)=>marks[i][axis]-atMark(raw,p));
    const weights=solve(matrix,residual);
    const out=raw.slice();
    for(let k=0;k<1024;k++){
        let a=raw[k];
        for(let i=0;i<rows.length;i++)a+=weights[i]*rows[i][k];
        out[k]=Math.min(127,Math.max(0,a));
    }
    // A height correction can extend slightly outside the volume. Clamping
    // then changes a subcell mark's interpolated value. Project its three
    // vertices onto the required value with the box constraints in place.
    for(let i=0;i<marks.length;i++){
        const p=poses[i];
        for(let pass=0;pass<4;pass++){
            const delta=marks[i][axis]-atMark(out,p);
            if(Math.abs(delta)<1e-5)break;
            let den=0;
            for(let j=0;j<3;j++){
                const v=out[p.indices[j]];
                if(delta>0?v<127:v>0)den+=p.weights[j]**2;
            }
            if(!den)break;
            for(let j=0;j<3;j++){
                const k=p.indices[j];
                out[k]=Math.max(0,Math.min(127,out[k]+p.weights[j]*delta/den));
            }
        }
    }
    const result={...g,[key]:out};
    if(marks.some(p=>Math.abs(surfaceAt(result,p)-p[axis])>0.001)) {
        throw Error("Cannot fit these marks within the cube. Move them farther apart.");
    }
    return result;
}

function suggest(g,other,visited) {
    // Pick a well separated place to inspect. A discrepancy can also come
    // from the second method being wrong, so never select its height as truth.
    const axis=g.axes[1],key="zyx"[axis],v=[g.z,g.y,g.x];
    const seed=visited[0], row=g.axes[0], col=g.axes[2];
    let best=null,top=-1;
    for(let k=0;k<1024;k++){
        const point=[v[0][k],v[1][k],v[2][k]];
        const gap=Math.abs(g[key][k]-other[key][k]);
        const d=Math.hypot(point[row]-seed[row],point[col]-seed[col]);
        if (d<28 || d>52 || Math.min(...point)<5 || Math.max(...point)>122)continue;
        let separation=Infinity;
        for(const p of visited)separation=Math.min(separation,Math.hypot(point[row]-p[row],point[col]-p[col]));
        if(separation<24)continue;
        const score=(2+Math.min(gap,12))*Math.min(separation,48);
        if(score>top) { top=score;best={point:point.map(Math.round),gap}; }
    }
    return best;
}

// Ask which of the three continuations is compatible with the new
// observations before imposing positional constraints. Retain all three scores.
function selectSurface(patch,joint,plane,marks) {
    if (marks.length<2)return {grid:patch,weights:[1,0,0]};
    const shapes=[patch,joint,plane],weights=[0.6,0.25,0.15],axis=patch.axes[1];
    for(let i=1;i<marks.length;i++){
        const p=marks[i];
        for(let j=0;j<3;j++){
            const r=surfaceAt(shapes[j],p)-p[axis];
            if(!Number.isFinite(r))throw Error("Choose a mark inside the projected patch");
            weights[j]*=0.02+0.98*Math.exp(-0.5*(r/2.5)**2);
        }
    }
    const sum=weights.reduce((x,y)=>x+y);
    for(let i=0;i<weights.length;i++) weights[i]/=sum;
    const key="zyx"[axis],values=patch[key].slice();
    for(let i=0;i<values.length;i++) {
        values[i]=weights[0]*patch[key][i]+weights[1]*joint[key][i]+weights[2]*plane[key][i];
    }
    const grid=correct({...patch,[key]:values},marks);
    return {grid,weights};
}

export {position, correct, surfaceAt, selectSurface, suggest};
