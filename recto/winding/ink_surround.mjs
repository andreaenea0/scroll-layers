// SPDX-License-Identifier: MIT
// Three aligned, adjacent-depth Villa outputs, stored as uint8 score maps.
function rankDepth(planes, w, h) {
    if (!Number.isInteger(w) || !Number.isInteger(h) || w <= 0 || h <= 0 ||
        w*h > 134217728 || planes.length !== 3 ||
        !planes.every(a => a instanceof Uint8Array && a.length === w*h))
        throw Error("Need three equal uint8 score planes");
    const [a,b,c] = planes;
    const stride = w+1;
    const integral = new Float64Array(stride*(h+1));
    const peak = new Uint8Array(w*h), score = new Uint16Array(w*h);
    const review = new Uint8Array(w*h);
    for (let y=0; y<h; ++y) {
        let s=0;
        for (let x=0; x<w; ++x) {
            const j=y*w+x;
            s+=Math.min(a[j],b[j],c[j]);
            integral[(y+1)*stride+x+1]=integral[y*stride+x+1]+s;
            peak[j]=Math.max(a[j],b[j],c[j]);
        }
    }
    const r=25;
    for (let y=0; y<h; ++y) {
        const lo=Math.max(0,y-r), hi=Math.min(h,y+r+1);
        for (let x=0; x<w; ++x) {
            const j=y*w+x, l=Math.max(0,x-r), u=Math.min(w,x+r+1);
            const sum=integral[hi*stride+u]-integral[hi*stride+l]-
                      integral[lo*stride+u]+integral[lo*stride+l];
            score[j]=peak[j]+Math.floor(4*Math.fround(sum/((hi-lo)*(u-l))));
            // Preserve a separate state for the weak responses under review.
            review[j]=peak[j]<128 ? 0 : (peak[j]>=136 || score[j]>=520 ? 255 : 128);
        }
    }
    return {peak,score,review};
}

export {rankDepth};
