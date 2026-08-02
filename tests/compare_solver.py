import importlib.util
import json
import numpy as np
from pathlib import Path

spec = importlib.util.spec_from_file_location('py_solver', 'R/py_solver.py')
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)

first_samps = [np.array([1.0, 1.2, 1.1]), np.array([1.4, 1.5, 1.3])]
res = mod.get_hs(
    first_samps=first_samps,
    psi1=0,
    psi2=0.1,
    K=2,
    alpha=0.05,
    beta=0.2,
    tol=1e-8,
    hd_start=[0.1, 0.1, 2, 2],
)

out_path = Path('tests/solver_reference.json')
out_path.write_text(json.dumps(res, indent=2))
print(f'wrote reference output to {out_path}')
