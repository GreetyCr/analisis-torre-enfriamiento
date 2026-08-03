from malla import Malla
import numpy as np

try:
    m = Malla(Nx=40, Nz=80)
    m.set_frontera_agua(Tw_in=313.15, Gw_in=2.5)
    m.set_frontera_aire(w_in=0.015, ima_in=50000)
    
    assert m.Tw[1, 1] == 313.15
    assert m.Gw[40, 1] == 2.5
    assert m.w[1, 1] == 0.015
    assert m.ima[1, 80] == 50000
    
    print("Malla initialized correctly.")
except Exception as e:
    print(f"Malla test failed: {e}")
    exit(1)
 