"""Offline synthetic integration test. Never reads the official CT or model files."""
import argparse
from pathlib import Path
import resource
import sys
import types

import snapshot
from batch import cpu_only


def no_real_weights(*args, **kwargs):
    raise RuntimeError('No real weights permitted in the synthetic test')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--light', action='store_true', help='allow missing numba/safetensors for synthetic check')
    parser.add_argument('--slow', action='store_true', help='include accepted rollout even without Numba')
    args = parser.parse_args()
    snapshot.verify_sources()
    if not args.light:
        snapshot.environment()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    torch = cpu_only(out)
    import numpy as np
    import backend
    print(backend.install(out), flush=True)
    if args.light:
        numba = types.ModuleType('numba')
        numba.njit = lambda **kwargs: lambda f: f
        sys.modules['numba'] = numba
        sys.modules['safetensors'] = types.ModuleType('safetensors')
        st = types.ModuleType('safetensors.torch')
        st.load_file = no_real_weights
        sys.modules['safetensors.torch'] = st
    from vc_reader.torch import sample_array
    from vesuvius.neural_tracing.tracers.shared.crop_sampling.normalization import zscore_crops
    from vesuvius.neural_tracing.tracers.sheets.tracing import inference
    from vesuvius.neural_tracing.tracers.sheets.tracing.ct_accept import CTAcceptPipeline, Local, SurfaceNet, Trust
    from vesuvius.neural_tracing.tracers.sheets.tracing.ct_accept.__main__ import _read_seed
    from vesuvius.neural_tracing.tracers.sheets.model import build_model
    from vesuvius.neural_tracing.tracers.sheets.config import Config
    v = torch.arange(16, dtype=torch.float32).reshape(2, 1, 2, 2, 2)
    p = torch.tensor([[[.5, .5, .5], [1., 1., 1.], [-.5, 1., 1.]]], dtype=torch.float32).repeat(2, 1, 1)
    np.testing.assert_array_equal(sample_array(v, p).numpy()[:, 0], [[3.5, 7., 1.5], [11.5, 15., 5.5]])
    normalized = zscore_crops(v)
    np.testing.assert_allclose(normalized.numpy(), ((v - v.mean((2, 3, 4), keepdim=True)) / np.sqrt(5.25)).numpy(),
                               rtol=2e-7)
    np.testing.assert_array_equal(zscore_crops(torch.ones_like(v)).numpy(), np.zeros(v.shape))
    np.testing.assert_array_equal(inference.connected_keep(np.array([[0, 0, 0], [.6, .2, .4], [.2, .9, .8]]), .50),
                                  [[1, 1, 1], [1, 0, 0], [0, 0, 0]])
    class Synthetic:
        shape = (1400,) * 3

        def read_region(self, origin, size):
            v = np.empty(tuple(size), dtype='u1')
            v[:] = ((np.arange(size[2]) + origin[2]) % 127).astype('u1')
            return v

    points = np.column_stack((np.full(7, 700.), np.full(7, 520.), np.arange(520., 881., 60.)))
    direction = np.tile([0., 1., 0.], (7, 1))
    with torch.inference_mode():
        cfg = Config()
        model = build_model(cfg).eval()
        pipe = CTAcceptPipeline.__new__(CTAcceptPipeline)
        pipe.device, pipe.cfg, pipe.villa = torch.device('cpu'), cfg, model
        xyz0, conf = pipe.baseline(Synthetic(), points, direction, threshold=0., steps=1)
        assert xyz0.shape == (2, 37, 3) and np.isfinite(conf).all(), xyz0.shape
        pipe.profile = SurfaceNet().eval()
        pipe.local = Local().eval()
        pipe.trust = [Trust(width=w).eval() for w in (48, 48, 64)]
        assert pipe._predict_sections(np.ones((2, 41, 9, 9), dtype='u1')).shape == (2, 25)
        assert pipe._predict_local(np.ones((2, 3, 64, 64), dtype='u1')).shape[0] == 2
        assert pipe._predict_trust(np.zeros((13, 37, 77), dtype='f4')).shape == (13, 37, 4)
        print('Synthetic Villa step and local, profile, trust network forwards OK', flush=True)
        if not args.light or args.slow:
            pipe.threshold = .92
            result = pipe.extend(Synthetic(), points, direction, mode='accepted')
            assert result.xyz.shape[:2] == result.keep.shape
            print('Synthetic accepted pipeline OK', flush=True)
    print('Peak RSS KiB', resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


if __name__ == '__main__':
    main()
