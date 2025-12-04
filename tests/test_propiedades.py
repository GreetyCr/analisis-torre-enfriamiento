import unittest
import numpy as np
from propiedades import cpa, pv_sat, cpv, cpw, ifg, wsw, ima_sat, Lewis_factor

class TestPropiedades(unittest.TestCase):
    
    def test_cpa_range(self):
        # Aire a 25°C (298.15 K) -> ~1005 J/kgK
        T = 298.15
        val = cpa(T)
        self.assertTrue(1000 < val < 1010, f"cpa({T}) = {val} fuera de rango esperado")

    def test_pv_sat_operational_range(self):
        # Test sugerido en INSTRUCCIONES: 25°C (298.15 K) -> ~3169 Pa
        T = 298.15
        val = pv_sat(T)
        # La fórmula dada da ~3160 Pa, el valor estándar es ~3169 Pa.
        # La instrucción dice: assert abs(val - 3169) < 10
        self.assertTrue(abs(val - 3169) < 10, f"pv_sat({T}) = {val} lejos de 3169 Pa")

        # Test a 45°C (máxima T experimental) -> ~9580 Pa (aprox)
        # Valor estándar ~9583 Pa.
        T_max = 273.15 + 45
        val_max = pv_sat(T_max)
        # Verificamos consistencia física (mayor que a 25°C)
        self.assertTrue(val_max > val, "pv_sat debe aumentar con T")
        self.assertTrue(9000 < val_max < 10000, f"pv_sat({T_max}) = {val_max} fuera de rango esperado")

    def test_cpw_range(self):
        # Agua a 25°C -> ~4180 J/kgK
        T = 298.15
        val = cpw(T)
        self.assertTrue(4170 < val < 4190, f"cpw({T}) = {val} fuera de rango esperado")

    def test_wsw_operational(self):
        # A 45°C
        T = 273.15 + 45
        val = wsw(T, patm=101325)
        # pv ~ 9500 Pa
        # wsw ~ 0.622 * 9500 / (101325 - 9500) ~ 0.064
        self.assertTrue(0.05 < val < 0.08, f"wsw({T}) = {val} fuera de rango esperado")
        
        # A 25°C
        T = 298.15
        val = wsw(T, patm=101325)
        # pv_sat ~ 3169 Pa
        # wsw ~ 0.622 * 3169 / (101325 - 3169) ~ 0.02
        self.assertTrue(0.01 < val < 0.03, f"wsw({T}) = {val} debería ser ~0.02")

    def test_lewis_factor(self):
        # Valores típicos
        w_s = 0.03
        w = 0.01
        lef = Lewis_factor(w_s, w)
        self.assertTrue(0.8 < lef < 1.0, f"Lewis_factor = {lef} fuera de rango típico (0.8-1.0)")

    def test_vectorization(self):
        # Verificar que funcionan con arrays de numpy
        T = np.array([290.0, 300.0, 310.0])
        res = cpa(T)
        self.assertEqual(len(res), 3)
        self.assertTrue(res[1] > 0)

if __name__ == '__main__':
    unittest.main()
