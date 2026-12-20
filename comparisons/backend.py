"""Small local CPU adapter for exactly the vc_reader calls used by PR 3024."""
import ctypes
import hashlib
import subprocess
import sys
import types

import numpy as np
from scipy import ndimage
import torch

from snapshot import SOURCES, verify_sources


def compile_backend(folder):
    """Compile the upstream denseForward and zscore_float CPU definitions verbatim."""
    verify_sources()
    reader = SOURCES / 'vc_reader'
    src = reader / 'src/cpp'
    resident = (src / 'sampling/resident.hpp').read_text()
    norm = (src / 'transforms/cpu/normalization.hpp').read_text()
    code = '''
#include <stdexcept>
#include "vc_reader/resident_sampling.hpp"
#include "sample_point.hpp"
#define VCR_RES_HD
''' + resident[resident.index('namespace vcr::sampling {'):resident.index('template<class Add>')] + '''
}
namespace vcr::transforms::normalization_detail {
''' + norm[norm.index('inline void require_finite'):norm.index('// Fixed segments and ordered reductions')] + '''
}
extern "C" int batch_zscore(float* x, size_t count, size_t n, double eps) {
    try {
        for (size_t i=0; i<count; i++)
            vcr::transforms::normalization_detail::zscore_float(x+i*n,n,eps);
    } catch (...) { return 1; }
    return 0;
}
extern "C" void sample(const float* vol, const float* points, float* out,
                       size_t b, size_t c, size_t nz, size_t ny, size_t nx, size_t q) {
    vcr::sampling::Dense s;
    s.values=vol; s.points=points; s.batches=b; s.channels=c; s.queries=q;
    s.shape[0]=nz; s.shape[1]=ny; s.shape[2]=nx;
    for (size_t i=0; i<b*c*q; i++) vcr::sampling::denseForward(s,out,i);
}
'''
    library = (folder / 'vc_cpu.so').absolute()
    if library.exists() or library.is_symlink():
        raise FileExistsError(library)
    flags = ['c++', '-std=c++20', '-O3', '-shared', '-fPIC']
    subprocess.run(flags + ['-I', str(src), '-I', str(reader / 'include'), '-x', 'c++', '-', '-o', str(library)],
                   check=True, input=code, text=True)
    lib = ctypes.CDLL(str(library))
    ptr, sz = ctypes.c_void_p, ctypes.c_size_t
    lib.batch_zscore.argtypes = [ptr, sz, sz, ctypes.c_double]
    lib.batch_zscore.restype = ctypes.c_int
    lib.sample.argtypes = [ptr, ptr, ptr, sz, sz, sz, sz, sz, sz]
    lib.sample.restype = None
    return lib, dict(compiler=subprocess.check_output(['c++', '--version'], text=True).splitlines()[0],
                     flags=flags[1:], wrapper_sha256=hashlib.sha256(code.encode()).hexdigest())


def labels(mask, *, connectivity):
    if connectivity != 4 or mask.ndim != 2:
        raise ValueError('Expected 2D 4-connected components')
    return ndimage.label(mask, ndimage.generate_binary_structure(2, 1))


def install(folder):
    """No training, arbitrary volume URIs, background threads or dynamic imports by the shim."""
    lib, details = compile_backend(folder)

    def sample_array(values, points):
        if (values.dtype != torch.float32 or points.dtype != torch.float32 or
                values.device.type != 'cpu' or points.device.type != 'cpu' or
                values.ndim != 5 or points.ndim < 3 or points.shape[-1] != 3 or
                points.shape[0] != values.shape[0] or not min(*values.shape, *points.shape)):
            raise ValueError('Expected non-empty float32 BCDHW and B...3 CPU tensors')
        v, p = values.contiguous(), points.contiguous()
        out = torch.empty((*v.shape[:2], *p.shape[1:-1]), dtype=torch.float32, device='cpu')
        lib.sample(v.data_ptr(), p.data_ptr(), out.data_ptr(), *v.shape, p.numel() // (3 * v.shape[0]))
        return out

    class Normalize:
        def __init__(self, mode, *, nonzero, eps):
            if mode != 'zscore' or nonzero or eps != 1e-6:
                raise ValueError('Only Villa crop z-scoring supported')
            self.eps = eps

        def batch(self, x):
            if (x.ndim != 5 or x.shape[1] != 1 or x.dtype != torch.float32
                    or x.device.type != 'cpu' or not x.numel()):
                raise ValueError('Expected float32 B1DHW on CPU')
            y = x.clone(memory_format=torch.contiguous_format)
            if lib.batch_zscore(y.data_ptr(), len(y), y.numel() // len(y), self.eps):
                raise ValueError('Invalid crop')
            return y

    def forbidden(*args, **kwargs):
        raise RuntimeError('This adapter supports direct CT reads and NPZ outputs only')

    if 'vc_reader' in sys.modules:
        raise RuntimeError('vc_reader already installed in this process')
    vc = types.ModuleType('vc_reader')
    sys.modules[vc.__name__] = vc
    for name, fields in {
        'cuda': dict(is_available=lambda: False),
        'transforms': dict(Normalize=Normalize),
        'reader': dict(ZarrReader=object, open_zarr=forbidden),
        'torch': dict(sample_array=sample_array),
        'tifxyz': dict(read=forbidden, write=forbidden),
        'geometry': dict(label_components=labels)
    }.items():
        mod = types.ModuleType(f'vc_reader.{name}')
        vars(mod).update(fields)
        sys.modules[mod.__name__] = mod
        setattr(vc, name, mod)
    sys.path.insert(0, str(SOURCES / 'vesuvius/src'))
    return details
