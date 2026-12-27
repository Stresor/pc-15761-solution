import sys, math, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lorentz_open as lo

for al in (2.0, 3.0):
    r = lo.levy_walk(200000, 1000, alpha=al, seed=7)
    T = (r['side'] > 0).mean()
    print(f"alpha={al}: T={T:.5f}  tau_n={r['n_exit'].mean():.1f}  "
          f"tau_phys={r['t_exit'].mean():.1f}")
    print(f"   SA refs: a/X={0.001:.5f}, sqrt(lnX)/X={math.sqrt(math.log(1000))/1000:.5f}")

r = lo.levy_walk(20000, 1000, alpha=2.0, seed=7, uniform_ic=True)
print("uniform ic alpha=2: tau_n =", round(r['n_exit'].mean()),
      " X^2/lnX =", round(1e6 / math.log(1000)))