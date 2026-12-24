"""Run a spectral candidate pass, then solve the temporal model on valid spectra."""
from copy import deepcopy
from datetime import datetime
import json
from temporal_settings import options


def fit_temporal(cfg, base, show, on_frame):
    from time_series import fit_series
    root = base / cfg.get('output_directory', 'results')
    out = root / ('series_' + datetime.now().strftime('%Y%m%d_%H%M%S_%f'))
    out.mkdir(parents=True)
    (out / 'config_used.json').write_text(json.dumps(cfg, ensure_ascii=False, indent=2), encoding='utf8')
    seed = deepcopy(cfg)
    seed['output_directory'] = str((out / 'candidates').resolve())
    seed['time_series']['temporal']['mode'] = 'independent'
    print('Step 1/2 - generating spectral candidates for ' + options(cfg)['mode'] + ' MAP', flush=True)
    summary, _ = fit_series(seed, base, show=False, _candidate_dir=out/'candidates')
    print('Step 2/2 - optimizing the temporal model', flush=True)
    from temporal_results import refine
    return refine(cfg, base, out, summary, show, on_frame)

