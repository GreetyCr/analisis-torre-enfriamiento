import numpy as np
import json
import sys
import os
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

# Agregar directorio actual al path
sys.path.insert(0, os.path.abspath('.'))

from solver_optimizado import SolverPoppe
from logger import SimulationLogger
import propiedades_numba as prop

def generar_analisis():
    print("="*60)
    print("GENERACIÓN DE ANÁLISIS Y GRÁFICOS")
    print("="*60)
    
    # Crear directorio figuras
    if not os.path.exists('figuras'):
        os.makedirs('figuras')
        
    # 1. Gráficos de Correlación (Paridad y Residuos)
    with open('resultados/correlacion_final.json', 'r') as f:
        corr = json.load(f)
        
    Sh_exp = np.array(corr['Sh'])
    Gw_Ga = np.array(corr['Gw_Ga'])
    C = corr['C']
    p = corr['p']
    Sh_pred = C * (Gw_Ga**p)
    
    # Paridad
    plt.figure(figsize=(6,6))
    plt.scatter(Sh_exp, Sh_pred, c='blue', s=100, alpha=0.7, edgecolors='k')
    min_val = min(Sh_exp.min(), Sh_pred.min()) * 0.9
    max_val = max(Sh_exp.max(), Sh_pred.max()) * 1.1
    plt.plot([min_val, max_val], [min_val, max_val], 'k--', label='1:1')
    plt.xlabel('Sh Experimental')
    plt.ylabel('Sh Predicho')
    plt.title('Diagrama de Paridad: Número de Sherwood')
    plt.grid(True, linestyle=':', alpha=0.6)
    plt.legend()
    plt.savefig('figuras/paridad_Sh.png', dpi=300, bbox_inches='tight')
    plt.close()
    
    # Residuos
    residuos = (Sh_exp - Sh_pred) / Sh_exp * 100
    corridas = [1, 2, 3, 4]
    
    plt.figure(figsize=(8,4))
    plt.bar(corridas, residuos, color='orange', edgecolor='k', alpha=0.7)
    plt.axhline(0, color='k', linewidth=1)
    plt.xlabel('Corrida Experimental')
    plt.ylabel('Error Relativo (%)')
    plt.title('Residuos del Ajuste de Correlación')
    plt.xticks(corridas)
    plt.grid(True, axis='y', linestyle=':', alpha=0.6)
    plt.ylim(min(residuos.min(), -5)*1.2, max(residuos.max(), 5)*1.2)
    plt.savefig('figuras/residuos_Sh.png', dpi=300, bbox_inches='tight')
    plt.close()
    
    print("✅ Gráficos de correlación generados")
    
    # 2. Mapas de Contorno (Diseño Final)
    try:
        Tw = np.load('resultados/dimensionamiento/Tw_final.npy')
        w = np.load('resultados/dimensionamiento/w_final.npy')
        ima = np.load('resultados/dimensionamiento/ima_final.npy')
        
        # Calcular Ta a partir de ima y w
        # ima = cpa*Ta + w*(ifg0 + cpv*Ta)
        # ima = Ta * (cpa + w*cpv) + w*ifg0
        # Ta = (ima - w*ifg0) / (cpa + w*cpv)
        # Usamos valores promedio de cp para despejar rápido o iterar?
        # Aprox: cpa=1006, cpv=1860, ifg0=2.5e6
        Ta = (ima - w*2501600.0) / (1006.0 + w*1860.0) 
        Ta_C = Ta - 273.15
        Tw_C = Tw - 273.15
        
        # Plot Tw
        plt.figure(figsize=(8,6))
        # Transponer para que X sea horizontal (i) y Z vertical (j)
        # Malla es [Nx, Nz]. Queremos Z en Y, X en X.
        # Tw[i,j] -> i es X, j es Z (altura).
        # Pero Z va de 0 a Lz (arriba a abajo o abajo a arriba?)
        # En solver: j=0 es entrada aire (abajo?), j=Nz es salida?
        # Revisar discretización: j es dirección Z (altura).
        # Agua entra arriba (j=Nz?) o j=0?
        # Solver: Tw[i,j] = Tw[i,j-1] + ... (avanza en j)
        # Agua fluye en dirección j?
        # Instrucciones: "Agua fluye hacia abajo (z aumenta hacia abajo)".
        # Aire fluye cruzado (x).
        # Entonces j=0 es TOP (entrada agua), j=Nz es BOTTOM (salida agua).
        # i=0 es entrada aire, i=Nx es salida aire.
        
        # Queremos plotear con Z invertido (0 arriba, Lz abajo) o normal.
        # X axis: Ancho torre (0 a Lx). Y axis: Altura (0 a Lz).
        
        plt.imshow(Tw_C.T, aspect='auto', cmap='coolwarm', origin='upper', 
                   extent=[0, 6.0, 1.0, 0]) # Extent [xmin, xmax, ymin, ymax]
        plt.colorbar(label='Temperatura Agua (°C)')
        plt.xlabel('Distancia Horizontal x (m) [Dirección Aire]')
        plt.ylabel('Altura z (m) [Dirección Agua]')
        plt.title('Perfil de Temperatura del Agua Tw(x,z)')
        plt.savefig('figuras/mapa_Tw.png', dpi=300, bbox_inches='tight')
        plt.close()
        
        # Plot Ta
        plt.figure(figsize=(8,6))
        plt.imshow(Ta_C.T, aspect='auto', cmap='viridis', origin='upper',
                   extent=[0, 6.0, 1.0, 0])
        plt.colorbar(label='Temperatura Aire (°C)')
        plt.xlabel('Distancia Horizontal x (m)')
        plt.ylabel('Altura z (m)')
        plt.title('Perfil de Temperatura del Aire Ta(x,z)')
        plt.savefig('figuras/mapa_Ta.png', dpi=300, bbox_inches='tight')
        plt.close()
        
        # Plot w
        plt.figure(figsize=(8,6))
        plt.imshow(w.T * 1000, aspect='auto', cmap='Blues', origin='upper',
                   extent=[0, 6.0, 1.0, 0])
        plt.colorbar(label='Humedad Absoluta (g/kg)')
        plt.xlabel('Distancia Horizontal x (m)')
        plt.ylabel('Altura z (m)')
        plt.title('Perfil de Humedad w(x,z)')
        plt.savefig('figuras/mapa_w.png', dpi=300, bbox_inches='tight')
        plt.close()
        
        print("✅ Mapas de contorno generados")
        
    except Exception as e:
        print(f"⚠️ Error generando mapas: {e}")

    # 3. Análisis de Sensibilidad
    print("\nIniciando Análisis de Sensibilidad...")
    
    # Cargar diseño final
    with open('resultados/diseno_final.json', 'r') as f:
        diseno = json.load(f)
        
    geo = {'Lx': diseno['Lx'], 'Ly': diseno['Ly'], 'Lz': diseno['Lz'], 'afi': 200.0}
    
    # Reconstruir solver base
    logger = SimulationLogger(base_dir="resultados/sensibilidad")
    
    # Calcular V_dot_a base
    T_dry_base = 29.0 + 273.15
    phi_base = 70.0
    pv = (phi_base/100.0) * prop.pv_sat(T_dry_base)
    w_base = 0.622 * pv / (101325.0 - pv)
    rho_base = prop.rho_aire(T_dry_base, 101325.0, w_base)
    
    Ga_des = diseno['Ga']
    Gw_des = diseno['Gw']
    
    op = {
        'V_dot_a': (Ga_des * (geo['Lz'] * geo['Ly'])) / rho_base,
        'patm': 101325.0
    }
    
    solver = SolverPoppe(geo, op, logger=logger)
    
    # A. Variación Ta (20-30°C)
    Ta_range = np.linspace(20, 35, 7) # Extendido un poco
    Tw_out_Ta = []
    
    print("  Variando Ta...")
    for Ta in Ta_range:
        # Recalcular condiciones entrada aire
        T_K = Ta + 273.15
        pv = (phi_base/100.0) * prop.pv_sat(T_K)
        # w cambia con T si phi es constante
        
        datos_sim = {
            'Ta_i': Ta,
            'Tw_i': diseno['Tw_in'],
            'phi_i': phi_base,
            'V_dot_w': (Gw_des * (geo['Lx'] * geo['Ly'])) / 998.0,
            'Tw_o': 28.0
        }
        
        # Ajustar V_dot_a para mantener Ga constante (densidad cambia)
        # Ojo: Ventilador volumétrico constante o másico constante?
        # Industrialmente: Volumétrico constante (RPM fijas).
        # Pero diseño asumió Ga constante.
        # Mantendremos Ga constante para ser consistentes con diseño.
        # w_in nuevo
        w_new = 0.622 * pv / (101325.0 - pv)
        rho_new = prop.rho_aire(T_K, 101325.0, w_new)
        solver.op['V_dot_a'] = (Ga_des * (geo['Lz'] * geo['Ly'])) / rho_new
        
        res = solver.solve_run(datos_sim, Nx=40, Nz=80, alpha=0.05, max_iter_gs=10000, tol_gs=1e-4)
        if res['converged']:
            Tw_out_Ta.append(res['Tw_out'] - 273.15)
        else:
            Tw_out_Ta.append(np.nan)
            
    # Plot Sensibilidad Ta
    plt.figure(figsize=(6,4))
    plt.plot(Ta_range, Tw_out_Ta, 'o-', color='crimson', linewidth=2)
    plt.axhline(28.0, color='k', linestyle='--', label='Límite Diseño (28°C)')
    plt.xlabel('Temperatura Ambiente Ta (°C)')
    plt.ylabel('Temperatura Salida Agua Tw,o (°C)')
    plt.title('Sensibilidad a Temperatura Ambiente (phi=70%)')
    plt.grid(True, linestyle=':', alpha=0.6)
    plt.legend()
    plt.savefig('figuras/sensibilidad_Ta.png', dpi=300, bbox_inches='tight')
    plt.close()
    
    # B. Variación Phi (50-95%)
    phi_range = np.linspace(50, 100, 6)
    Tw_out_phi = []
    
    print("  Variando Phi...")
    for phi in phi_range:
        T_K = T_dry_base
        pv = (phi/100.0) * prop.pv_sat(T_K)
        
        datos_sim = {
            'Ta_i': 29.0,
            'Tw_i': diseno['Tw_in'],
            'phi_i': phi,
            'V_dot_w': (Gw_des * (geo['Lx'] * geo['Ly'])) / 998.0,
            'Tw_o': 28.0
        }
        
        w_new = 0.622 * pv / (101325.0 - pv)
        rho_new = prop.rho_aire(T_K, 101325.0, w_new)
        solver.op['V_dot_a'] = (Ga_des * (geo['Lz'] * geo['Ly'])) / rho_new
        
        res = solver.solve_run(datos_sim, Nx=40, Nz=80, alpha=0.05, max_iter_gs=10000, tol_gs=1e-4)
        if res['converged']:
            Tw_out_phi.append(res['Tw_out'] - 273.15)
        else:
            Tw_out_phi.append(np.nan)
            
    # Plot Sensibilidad Phi
    plt.figure(figsize=(6,4))
    plt.plot(phi_range, Tw_out_phi, 's-', color='teal', linewidth=2)
    plt.axhline(28.0, color='k', linestyle='--', label='Límite Diseño (28°C)')
    plt.xlabel('Humedad Relativa (%)')
    plt.ylabel('Temperatura Salida Agua Tw,o (°C)')
    plt.title('Sensibilidad a Humedad Relativa (Ta=29°C)')
    plt.grid(True, linestyle=':', alpha=0.6)
    plt.legend()
    plt.savefig('figuras/sensibilidad_phi.png', dpi=300, bbox_inches='tight')
    plt.close()
    
    # C. Simulación Lluvia (Phi=100%)
    # Ya incluido en el loop anterior (último punto)
    Tw_lluvia = Tw_out_phi[-1]
    print(f"✅ Análisis completado. Tw_salida en lluvia (100%): {Tw_lluvia:.2f} °C")
    
    # Guardar datos sensibilidad
    sens_data = {
        'Ta_range': list(Ta_range),
        'Tw_out_Ta': Tw_out_phi, # BUG: Asigné variable incorrecta, corregir
        'phi_range': list(phi_range),
        'Tw_out_phi': Tw_out_phi
    }
    # Corregir bug variable
    sens_data['Tw_out_Ta'] = Tw_out_Ta
    
    with open('resultados/sensibilidad_data.json', 'w') as f:
        json.dump(sens_data, f, indent=2)

if __name__ == "__main__":
    generar_analisis()
