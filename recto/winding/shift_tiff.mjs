function decodeLZW(src, n) {
  // TIFF switches widths one code earlier than GIF. Codes are read MSB first.
  const out = new Uint8Array(n), prefix = new Uint16Array(4096);
  const suffix = new Uint8Array(4096), stack = new Uint8Array(4096);
  let byte = 0, acc = 0, bits = 0, width = 9, next = 258;
  let previous = -1, first = 0, p = 0;
  while (true) {
    while (bits < width) {
      if (byte >= src.length) throw Error("Truncated LZW stream");
      acc = (acc << 8) | src[byte++];
      bits += 8;
    }
    bits -= width;
    const code = (acc >>> bits) & ((1 << width) - 1);
    if (code === 257) break;
    if (code === 256) {
      width = 9;
      next = 258;
      previous = -1;
      continue;
    }
    if (code > next || (previous < 0 && code >= 256)) throw Error("Invalid LZW code");
    let i = code, top = 0;
    if (code === next) {
      stack[top++] = first;
      i = previous;
    }
    while (i >= 258) {
      stack[top++] = suffix[i];
      i = prefix[i];
    }
    first = i;
    if (p + top >= n) throw Error("LZW output exceeds declared block");
    out[p++] = first;
    while (top > 0) out[p++] = stack[--top];
    if (previous >= 0 && next < 4096) {
      prefix[next] = previous;
      suffix[next] = first;
      next++;
      if (width < 12 && next === (1 << width) - 1) width++;
    }
    previous = code;
  }
  if (p !== n) throw Error("Short LZW output");
  return out;
}

// Minimal grayscale TIFF support for prediction maps and TIFXYZ coordinates.
// Read only local, trusted research files. No package install is required.
function directory(a) {
    if (!(a instanceof Uint8Array)) throw Error("Need TIFF bytes");
    const v = new DataView(a.buffer, a.byteOffset, a.byteLength);
    const u16 = i => v.getUint16(i,true);
    const u32 = i => v.getUint32(i,true);
    const u64 = i => {
        const n = Number(v.getBigUint64(i,true));
        if (!Number.isSafeInteger(n)) throw Error("Offset exceeds JS safe range");
        return n;
    };
    const big = u16(2) === 43;
    if (u16(0)!==0x4949 || !(u16(2)===42 || (big && u16(4)===8 && u16(6)===0))) {
        throw Error("Expected little-endian TIFF or BigTIFF");
    }
    const l=big?8:4, m=big?8:2, ptr=big?u64:u32;
    const ifd=ptr(l), nTags=(big?ptr:u16)(ifd), tags={};
    if (nTags>4096) throw Error("Excessive TIFF tags");
    const use = new Set([256,257,258,259,262,266,273,274,277,278,279,284,317,322,323,324,325,339]);
    for (let k=0; k<nTags; k++) {
        const p=ifd+m+(4+l*2)*k, key=u16(p);
        if (!use.has(key)) continue;
        const type=u16(p+2), n=ptr(p+4);
        const size = {3:2,4:4,16:8}[type];
        if (!size || !n || n>1000000) throw Error("Unsupported TIFF field " + key);
        const pos = n*size <= l ? p+4+l : ptr(p+4+l);
        const read = size===2 ? u16 : size===4 ? u32 : u64;
        tags[key] = Array.from({length:n}, (_,i)=>read(pos+i*size));
    }
    if (ptr(ifd+m+(4+l*2)*nTags)) throw Error("Expected one image plane");
    return tags;
}

function readTiff(a, inflate) {
    if (new Uint16Array(new Uint8Array([1,0]).buffer)[0]!==1) throw Error("Little-endian host required");
    const t=directory(a);
    function one(k,fallback) {
        if (!t[k]) return fallback;
        if (t[k].length!==1) throw Error("Expected a single grayscale plane");
        return t[k][0];
    }
    const w=one(256), h=one(257), bits=one(258), fmt=one(339,1);
    const compression=one(259,1), predictor=one(317,1);
    if (!w || !h || w*h>134217728 || one(277,1)!==1 || one(262)!==1 ||
        one(266,1)!==1 || one(274,1)!==1 || one(284,1)!==1 ||
        !((bits===32 && fmt===3) || (bits===8 && fmt===1)) ||
        !(predictor===1 || (predictor===2 && bits===8))) {
        throw Error("Need a top-left uint8 or float32 grayscale image with no floating-point predictor");
    }
    const tiled=!!t[324];
    const tw=tiled?one(322):w, th=tiled?one(323):Math.min(h,one(278,h));
    const offsets=t[tiled?324:273], lengths=t[tiled?325:279], step=bits/8;
    if (!tw || !th || tw*th>134217728 || !offsets || !lengths ||
        offsets.length!==lengths.length || offsets.length!==Math.ceil(w/tw)*Math.ceil(h/th)) {
        throw Error("Inconsistent TIFF block layout");
    }
    const output=new Uint8Array(w*h*step);
    let b=0;
    for (let y=0;y<h;y+=th) for (let x=0;x<w;x+=tw,b++) {
        const rows=Math.min(th,h-y), cols=Math.min(tw,w-x);
        const bytes=(tiled?th:rows)*tw*step;
        const start=offsets[b], end=start+lengths[b];
        if (end>a.length || !lengths[b]) throw Error("Missing TIFF block");
        const block=a.subarray(start,end);
        let buf;
        if (compression===1) buf=block;
        else if (compression===5) buf=decodeLZW(block,bytes);
        else if (compression===8 || compression===32946) buf=inflate(block,bytes);
        else throw Error("Unsupported TIFF compression " + compression);
        if (buf.length!==bytes) throw Error("Invalid TIFF block length");
        for (let row=0;row<rows;row++) {
            const target=((row+y)*w+x)*step;
            const source=row*tw*step;
            output.set(buf.subarray(source,source+cols*step),target);
            if (predictor===2) for (let i=1;i<cols;i++) output[target+i]+=output[target+i-1];
        }
    }
    return {w,h,data:bits===32?new Float32Array(output.buffer):output};
}

function writeTiff(w,h,a) {
    const floating=a instanceof Float32Array;
    if ((!floating && !(a instanceof Uint8Array)) || w*h!==a.length ||
        !Number.isInteger(w) || !Number.isInteger(h) || w<=0 || h<=0 ||
        w*h>134217728) throw Error("Need one float32 or uint8 raster");
    const offset=160;
    const tags=[
        [256,4,w],[257,4,h],[258,3,floating?32:8],[259,3,1],[262,3,1],
        [273,4,offset],[277,3,1],[278,4,h],[279,4,a.byteLength],[339,3,floating?3:1]
    ];
    const b=new Uint8Array(offset+a.byteLength), v=new DataView(b.buffer);
    v.setUint16(0,0x4949,true);
    v.setUint16(2,42,true);
    v.setUint32(4,8,true);
    v.setUint16(8,tags.length,true);
    tags.forEach(([tag,type,value],i)=>{
        const k=10+i*12;
        v.setUint16(k,tag,true);
        v.setUint16(k+2,type,true);
        v.setUint32(k+4,1,true);
        v.setUint32(k+8,value,true);
    });
    b.set(new Uint8Array(a.buffer,a.byteOffset,a.byteLength),offset);
    return b;
}

export {readTiff, writeTiff};
