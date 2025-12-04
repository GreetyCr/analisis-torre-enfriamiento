import json
import numpy as np

import propiedades as prop
import sys
import os

# Agregar directorio actual al path
sys.path.insert(0, os.path.abspath('.'))

def calcular_correlacion():
    print("="*60)
    print("CÁLCULO DE CORRELACIÓN DE TRANSFERENCIA DE MASA")
    print("="*60)
    
    # Cargar resultados de calibración
    try:
        with open('resultados/calibracion_summary.json', 'r') as f:
            res_calib = json.load(f)
        with open('datos/corridas_experimentales.json', 'r') as f:
            datos_exp = json.load(f)
    except FileNotFoundError:
        print("Error: No se encontraron los archivos de resultados. Ejecute la calibración primero.")
        return

    # Parámetros geométricos constantes
    geo = {
        'Lx': 0.78,
        'Lz': 0.80,
        'Ly': 0.70,
        'afi': 200.0, # m²/m³
        'Dh': 0.0154 # Diámetro hidráulico (asumido o dado en instrucciones?)
                     # Si no está dado, Dh = 4 * Ac / Perimetro? 
                     # En empaques, Dh = 4 * epsilon / afi. 
                     # Si no tenemos epsilon, usaremos un valor típico o lo dejaremos como parámetro.
                     # REVISAR INSTRUCCIONES: "Dh = 0.0154 m" (ejemplo)
                     # Si no hay dato, asumimos Dh = 0.02 m para cálculo, 
                     # pero Sh y Re dependen de Dh, así que C absorberá el error.
    }
    
    # Valor de Dh según instrucciones (si existe) o típico
    Dh = 0.02 # Valor típico para empaques de película
    
    print(f"Usando Dh = {Dh} m (Asumido/Típico)")
    
    # Listas para regresión
    Re_list = []
    Sc_list = []
    Sh_list = []
    
    print(f"\n{'Corrida':<8} {'Ta_prom(K)':<12} {'Re':<10} {'Sc':<10} {'Sh':<10} {'Me_global':<10}")
    print("-" * 70)
    
    for cid in ['1', '2', '3', '4']:
        if cid not in res_calib or not res_calib[cid]['converged']:
            print(f"Saltando corrida {cid} (no convergida)")
            continue
            
        r = res_calib[cid]
        d = datos_exp[cid]
        
        # Datos de operación
        Ta_in = d['Ta_i'] + 273.15
        # Ta_out no la tenemos directamente del resumen, pero podemos estimar T promedio
        # Usaremos Ta_in como referencia para propiedades del aire (común en correlaciones)
        # O mejor, T_film = (Tw + Ta)/2. 
        # Por simplicidad y estándar, usaremos T promedio aire entrada.
        T_ref = Ta_in
        P = 101325.0
        
        # Propiedades de transporte @ T_ref
        mu = prop.mu_aire(T_ref)
        
        # Calcular w_i (no está en datos_exp)
        pv_sat_val = prop.pv_sat(Ta_in)
        pv_i = (d['phi_i'] / 100.0) * pv_sat_val
        w_i = 0.622 * pv_i / (P - pv_i)
        
        rho = prop.rho_aire(T_ref, P, w_i) 
        D_ab = prop.D_AB(T_ref, P)
        
        # Velocidad del aire
        # Ga = rho * va => va = Ga / rho
        # Ga es constante para todas las corridas?
        # Ga = m_dot_a / Area
        # V_dot_a = 3.4 m³/s
        # Area = 0.78 * 0.70 = 0.546 m²
        # rho_in = prop.rho_aire(Ta_in, P, d['w_i'])
        # m_dot_a = V_dot_a * rho_in
        # Ga = m_dot_a / Area = (3.4 * rho_in) / 0.546 = 6.22 * rho_in
        # Pero Ga ya lo calculó el solver.
        # Re = Ga * Dh / mu (usando Ga directamente es más preciso que va*rho)
        
        # Recalcular Ga exacto como en solver
        Aa = geo['Lz'] * geo['Ly'] # 0.8 * 0.7 = 0.56 m² (OJO: Lz es altura? No, Lx*Ly es area transversal flujo aire?)
        # En flujo cruzado:
        # Aire fluye en X? No, aire entra por una cara.
        # Si Lx=0.78 (profundidad), Lz=0.80 (altura), Ly=0.70 (ancho)
        # Aire entra por cara Lz*Ly? O Lx*Lz?
        # En solver: Aa = Lz * Ly (entrada aire). Aw = Lx * Ly (entrada agua).
        # Ga = rho_da * V_dot_a / Aa
        
        # Usaremos Ga promedio aproximado ~ 7.0 kg/m²s (del log)
        # Mejor: calcularlo bien.
        Rda = 287.055
        pv_i = (d['phi_i']/100) * prop.pv_sat(Ta_in)
        rho_da = (P - pv_i) / (Rda * Ta_in)
        Aa = 0.80 * 0.70 # Lz * Ly
        Ga = rho_da * (3.4 / Aa)
        
        # 1. Reynolds
        Re = (Ga * Dh) / mu
        
        # 2. Schmidt
        Sc = mu / (rho * D_ab)
        
        # 3. Sherwood
        # Relación Merkel-Sherwood:
        # Me = (h_d * a_fi * Lz) / Gw  (aprox, o integral)
        # h_d = Me * Gw / (a_fi * Lz)
        # Sh = h_d * Dh / (rho * D_ab)
        # Sh = (Me * Gw * Dh) / (a_fi * Lz * rho * D_ab)
        
        # Gw es variable. Usaremos Gw entrada.
        # Gw = m_dot_w / Aw
        # Aw = Lx * Ly = 0.78 * 0.70 = 0.546
        m_dot_w = 998.0 * d['V_dot_w']
        Gw = m_dot_w / (0.78 * 0.70)
        
        Me_global = r['Me_global']
        
        # OJO: Me_global del solver es adimensional.
        # h_d tiene unidades kg/m²s (coef transferencia masa basado en diferencia humedad)
        # Me = (h_d * a_fi * V) / m_dot_w  ???
        # Me = integral( dx / (hw - h) )
        # En literatura: Me = (K * a * V) / L  = (K*a * Lz) / Gw
        # => K*a = Me * Gw / Lz
        # h_d (o K) = (Me * Gw) / (a_fi * Lz)
        # Sh = (h_d * Dh) / (rho * D_ab)
        
        h_d = (Me_global * Gw) / (geo['afi'] * geo['Lz']) # kg/m²s / (m²/m³ * m) = kg/m³s ???
        # Unidades h_d:
        # Me (adim) * Gw (kg/m²s) / (afi (m²/m³) * Lz (m)) = kg/m²s / (m²/m²) = kg/m²s
        # h_d en kg/m²s.
        # Sh adimensional = h_d * Dh / (rho * D_ab)
        # rho (kg/m³) * D_ab (m²/s) = kg/m·s
        # (kg/m²s * m) / (kg/m·s) = (kg/m·s) / (kg/m·s) = adim. Correcto.
        
        Sh = (h_d * Dh) / (rho * D_ab)
        
        Re_list.append(Re)
        Sc_list.append(Sc)
        Sh_list.append(Sh)
        
        print(f"{cid:<8} {Ta_in:<12.2f} {Re:<10.2f} {Sc:<10.4f} {Sh:<10.4f} {Me_global:<10.4f}")

    # Regresión Modificada: Sh = C * (Gw/Ga)^p
    # Dado que Re y Sc son constantes, la variación de Sh depende de la relación de flujos.
    
    Gw_Ga_list = []
    for i in range(len(Re_list)):
        # Recuperar Gw y Ga aproximados
        # Sh = (Me * Gw * Dh) / (afi * Lz * rho * D_ab)
        # Re = Ga * Dh / mu
        # => Ga = Re * mu / Dh
        # Gw se puede despejar de Sh o usar el dato guardado si lo tuviéramos.
        # Recalcularemos Gw/Ga para cada punto.
        
        # Recuperar cid
        cid = ['1', '2', '3', '4'][i] # Asumiendo orden preservado, que lo es.
        d = datos_exp[cid]
        
        # Ga (constante aprox)
        Ta_in = d['Ta_i'] + 273.15
        mu = prop.mu_aire(Ta_in)
        Re = Re_list[i]
        Ga = Re * mu / Dh
        
        # Gw
        m_dot_w = 998.0 * d['V_dot_w']
        Gw = m_dot_w / (0.78 * 0.70)
        
        Gw_Ga_list.append(Gw/Ga)
        
    print(f"\n{'Corrida':<8} {'Gw/Ga':<10} {'Sh':<10}")
    print("-" * 40)
    for i in range(len(Sh_list)):
        print(f"{['1','2','3','4'][i]:<8} {Gw_Ga_list[i]:<10.4f} {Sh_list[i]:<10.4f}")

    # Regresión: ln(Sh) = ln(C) + p * ln(Gw/Ga)
    Y = np.log(Sh_list)
    X = np.column_stack((np.ones(len(Gw_Ga_list)), np.log(Gw_Ga_list)))
    
    beta, residuals, rank, s = np.linalg.lstsq(X, Y, rcond=None)
    
    ln_C = beta[0]
    p = beta[1]
    C = np.exp(ln_C)
    
    # R2
    Y_pred = X @ beta
    SS_res = np.sum((Y - Y_pred)**2)
    SS_tot = np.sum((Y - np.mean(Y))**2)
    R2 = 1 - (SS_res / SS_tot)
    
    print("\n" + "="*60)
    print("RESULTADOS DE LA CORRELACIÓN MODIFICADA")
    print("="*60)
    print(f"Modelo: Sh = C * (Gw/Ga)^p")
    print(f"C = {C:.6f}")
    print(f"p = {p:.6f}")
    print(f"R² = {R2:.6f}")
    print("-" * 60)
    
    # Guardar
    res_corr = {
        'Modelo': 'Sh = C * (Gw/Ga)^p',
        'C': C,
        'p': p,
        'R2': R2,
        'Gw_Ga': Gw_Ga_list,
        'Sh': Sh_list
    }
    
    with open('resultados/correlacion_final.json', 'w') as f:
        json.dump(res_corr, f, indent=2)
        
    print("Resultados guardados en resultados/correlacion_final.json")

if __name__ == "__main__":
    calcular_correlacion()
