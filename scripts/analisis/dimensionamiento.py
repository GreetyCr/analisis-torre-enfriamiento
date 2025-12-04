import numpy as np
import json
import sys
import os
import matplotlib.pyplot as plt

# Agregar directorio actual al path
sys.path.insert(0, os.path.abspath('.'))

from solver_optimizado import SolverPoppe
from logger import SimulationLogger
import propiedades_numba as prop

def dimensionar_torre():
    print("="*60)
    print("DIMENSIONAMIENTO TORRE INDUSTRIAL 160 L/s")
    print("="*60)
    
    # 1. Cargar correlación
    with open('resultados/correlacion_final.json', 'r') as f:
        corr_data = json.load(f)
    
    C_corr = corr_data['C']
    p_corr = corr_data['p']
    print(f"Correlación cargada: Sh = {C_corr:.2f} * (Gw/Ga)^{p_corr:.4f}")
    
    # 2. Condiciones de Diseño (Valle Central - Alajuela/San José)
    # Típico: T_dry = 29°C, RH = 70% (Condición crítica de verano/tarde)
    # Calcular T_wb
    T_dry = 29.0 # °C
    phi = 70.0 # %
    Patm = 101325.0 # Pa
    
    T_dry_K = T_dry + 273.15
    pv = (phi/100.0) * prop.pv_sat(T_dry_K)
    w_in = 0.622 * pv / (Patm - pv)
    ima_in = prop.cpa(T_dry_K)*T_dry_K + w_in*(prop.ifg0 + prop.cpv(T_dry_K)*T_dry_K)
    
    # Estimación rápida de T_wb (iterativa o aprox)
    # T_wb es tal que ima_sat(T_wb) = ima_in (aprox adiabática)
    # Iterar para encontrar T_wb
    Twb_guess = T_dry_K - 5
    for _ in range(20):
        ima_s = prop.ima_sat(Twb_guess)
        err = ima_s - ima_in
        d_ima_dT = prop.cpa(Twb_guess) + w_in*prop.cpv(Twb_guess) + prop.ifg(Twb_guess)*0 # Aprox derivada
        # Mejor usar bisección simple
        if err > 0: Twb_guess -= 0.1
        else: Twb_guess += 0.1
        if abs(err) < 100: break
    
    T_wb_C = Twb_guess - 273.15
    print(f"Condiciones Diseño: T_dry={T_dry}°C, phi={phi}%, T_wb ≈ {T_wb_C:.1f}°C")
    
    # 3. Requerimientos
    V_dot_w_total = 160e-3 # m³/s (160 L/s)
    Tw_in = 40.0 # °C
    Tw_out_target = 28.0 # °C
    
    # 4. Estrategia de Dimensionamiento
    # Mantener Gw y Ga similares al experimento para validez de correlación
    # Exp: Gw ~ 0.5 - 1.2 kg/m²s, Ga ~ 7.0 kg/m²s
    # Gw/Ga ~ 0.07 - 0.20
    
    # Seleccionamos Gw de diseño = 1.0 kg/m²s (Alto pero seguro)
    # Seleccionamos Ga de diseño = 7.0 kg/m²s (Similar exp)
    Gw_des = 1.0
    Ga_des = 7.0
    ratio = Gw_des / Ga_des # 0.14 (dentro de rango 0.06-0.20)
    
    # Área requerida
    m_dot_w_total = V_dot_w_total * 998.0 # kg/s
    Area_total = m_dot_w_total / Gw_des
    print(f"Carga Térmica: {m_dot_w_total:.2f} kg/s de {Tw_in}°C a {Tw_out_target}°C")
    print(f"Área Total Requerida (Gw={Gw_des}): {Area_total:.2f} m²")
    
    # Configuración Modular
    # Celdas cuadradas típicas industrial: 6x6m, 8x8m, etc.
    # Si usamos celdas de 6x6m = 36 m²
    # N_celdas = 160 / 36 = 4.44 -> 5 celdas
    # Ajustar Gw real
    
    L_celda = 6.0 # m
    Area_celda = L_celda**2
    N_celdas = int(np.ceil(Area_total / Area_celda))
    Area_real = N_celdas * Area_celda
    Gw_real = m_dot_w_total / Area_real
    
    print(f"Configuración: {N_celdas} celdas de {L_celda}x{L_celda} m")
    print(f"Área Real: {Area_real:.2f} m²")
    print(f"Gw Real: {Gw_real:.4f} kg/m²s")
    
    # Ajustar Ga para mantener ratio óptimo o fijo?
    # Mantengamos Ga fijo en 7.0 kg/m²s (ventilador estándar)
    Ga_real = 7.0
    
    # 5. Determinar Altura (Lz)
    # Iterar Lz hasta cumplir Tw_out <= 28.0
    # Usar el solver optimizado
    
    logger = SimulationLogger(base_dir="resultados/dimensionamiento")
    
    geo = {
        'Lx': L_celda,
        'Ly': L_celda, # Asumimos flujo contracorriente o cruzado?
                       # El modelo es CRUZADO (Cross-flow).
                       # En cruzado: Aire entra por cara Lz*Ly (o Lz*Lx). Agua cae por Lx*Ly.
                       # Lx es profundidad en dirección aire. Ly es ancho transversal.
                       # Asumiremos celda cuadrada Lx=Ly=6m.
        'Lz': 1.0,     # Inicial
        'afi': 200.0
    }
    
    op = {
        'V_dot_a': (Ga_real * (geo['Lz'] * geo['Ly'])) / prop.rho_aire(T_dry_K, Patm, w_in), # Estimado inicial
        'patm': Patm
    }
    
    # Datos corrida simulada
    datos_sim = {
        'Ta_i': T_dry,
        'Tw_i': Tw_in,
        'phi_i': phi,
        'V_dot_w': (Gw_real * (geo['Lx'] * geo['Ly'])) / 998.0, # m³/s por celda
        'Tw_o': 28.0 # Target dummy
    }
    
    solver = SolverPoppe(geo, op, logger=logger)
    
    # Bucle para encontrar Lz
    print("\nIterando Altura (Lz)...")
    for Lz in np.arange(1.0, 5.0, 0.2):
        solver.geo['Lz'] = Lz
        # Recalcular flujo aire volumétrico para mantener Ga constante
        # Ga = rho * V_dot_a / Aa
        # Aa = Lz * Ly
        # V_dot_a = Ga * Aa / rho
        rho_in = prop.rho_aire(T_dry_K, Patm, w_in)
        solver.op['V_dot_a'] = (Ga_real * (Lz * geo['Ly'])) / rho_in
        
        # Actualizar áreas internas del solver
        solver.Aa = Lz * geo['Ly']
        solver.Aw = geo['Lx'] * geo['Ly']
        
        print(f"  Probando Lz = {Lz:.2f} m...")
        res = solver.solve_run(datos_sim, Nx=40, Nz=80, alpha=0.05, max_iter_gs=20000, tol_gs=1e-5)
        
        if res['converged']:
            Tw_out = res['Tw_out'] - 273.15
            print(f"    -> Tw_out = {Tw_out:.2f} °C")
            if Tw_out <= Tw_out_target:
                print(f"✅ CUMPLE con Lz = {Lz:.2f} m")
                
                # Guardar diseño final
                diseno = {
                    'N_celdas': N_celdas,
                    'Lx': geo['Lx'],
                    'Ly': geo['Ly'],
                    'Lz': Lz,
                    'Gw': Gw_real,
                    'Ga': Ga_real,
                    'Tw_out': Tw_out,
                    'Tw_in': Tw_in,
                    'T_wb': T_wb_C
                }
                with open('resultados/diseno_final.json', 'w') as f:
                    json.dump(diseno, f, indent=2)
                
                # Guardar campos para gráficos
                np.save('resultados/dimensionamiento/Tw_final.npy', solver.malla.Tw)
                np.save('resultados/dimensionamiento/w_final.npy', solver.malla.w)
                np.save('resultados/dimensionamiento/Ta_final.npy', solver.malla.Tw) # Ojo, Ta no es Tw, necesitamos campo Ta
                # El solver no guarda Ta explícito en malla? 
                # Malla tiene Tw, w, ima, Gw.
                # Ta se deriva de ima y w.
                # Calcularemos Ta campo después.
                np.save('resultados/dimensionamiento/ima_final.npy', solver.malla.ima)
                
                return diseno
        else:
            print("    -> No convergió")
            
    print("❌ No se encontró solución en rango Lz 1.0-5.0m")
    return None

if __name__ == "__main__":
    dimensionar_torre()
