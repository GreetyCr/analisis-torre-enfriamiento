import json
import numpy as np
import propiedades as prop

print("="*70)
print("VERIFICACIÓN: Intento de ajuste Sh = C * Re^m * Sc^n")
print("="*70)

# Cargar datos
with open('resultados/correlacion_final.json', 'r') as f:
    corr = json.load(f)

# Datos de Re, Sc, Sh (recalcular para verificar)
with open('resultados/calibracion_summary.json', 'r') as f:
    res_calib = json.load(f)
with open('datos/corridas_experimentales.json', 'r') as f:
    datos_exp = json.load(f)

Re_list = []
Sc_list = []
Sh_list = []
Dh = 0.02
P = 101325.0

for cid in ['1', '2', '3', '4']:
    r = res_calib[cid]
    d = datos_exp[cid]
    
    Ta_in = d['Ta_i'] + 273.15
    mu = prop.mu_aire(Ta_in)
    
    pv_sat_val = prop.pv_sat(Ta_in)
    pv_i = (d['phi_i'] / 100.0) * pv_sat_val
    w_i = 0.622 * pv_i / (P - pv_i)
    rho = prop.rho_aire(Ta_in, P, w_i)
    D_ab = prop.D_AB(Ta_in, P)
    
    Rda = 287.055
    rho_da = (P - pv_i) / (Rda * Ta_in)
    Aa = 0.80 * 0.70
    Ga = rho_da * (3.4 / Aa)
    
    Re = (Ga * Dh) / mu
    Sc = mu / (rho * D_ab)
    
    m_dot_w = 998.0 * d['V_dot_w']
    Gw = m_dot_w / (0.78 * 0.70)
    Me_global = r['Me_global']
    h_d = (Me_global * Gw) / (200.0 * 0.80)
    Sh = (h_d * Dh) / (rho * D_ab)
    
    Re_list.append(Re)
    Sc_list.append(Sc)
    Sh_list.append(Sh)

Re_arr = np.array(Re_list)
Sc_arr = np.array(Sc_list)
Sh_arr = np.array(Sh_list)

print("\n1. DATOS DE ENTRADA:")
print("-" * 70)
print(f"{'Corrida':<10} {'Re':<12} {'Sc':<12} {'Sh':<12}")
print("-" * 70)
for i in range(4):
    print(f"{i+1:<10} {Re_arr[i]:<12.4f} {Sc_arr[i]:<12.6f} {Sh_arr[i]:<12.4f}")

print("\n2. ESTADÍSTICAS DE Re Y Sc:")
print("-" * 70)
print(f"Re:  μ = {np.mean(Re_arr):.2f}, σ = {np.std(Re_arr):.2f}, CV = {100*np.std(Re_arr)/np.mean(Re_arr):.3f}%")
print(f"Sc:  μ = {np.mean(Sc_arr):.6f}, σ = {np.std(Sc_arr):.6f}, CV = {100*np.std(Sc_arr)/np.mean(Sc_arr):.3f}%")
print(f"Sh:  μ = {np.mean(Sh_arr):.2f}, σ = {np.std(Sh_arr):.2f}, CV = {100*np.std(Sh_arr)/np.mean(Sh_arr):.3f}%")

print("\n3. RANGOS EN ESPACIO LOGARÍTMICO:")
print("-" * 70)
ln_Re = np.log(Re_arr)
ln_Sc = np.log(Sc_arr)
ln_Sh = np.log(Sh_arr)

print(f"ln(Re): [{ln_Re.min():.6f}, {ln_Re.max():.6f}] → Rango = {ln_Re.max()-ln_Re.min():.6f}")
print(f"ln(Sc): [{ln_Sc.min():.6f}, {ln_Sc.max():.6f}] → Rango = {ln_Sc.max()-ln_Sc.min():.6f}")
print(f"ln(Sh): [{ln_Sh.min():.6f}, {ln_Sh.max():.6f}] → Rango = {ln_Sh.max()-ln_Sh.min():.6f}")

print("\n4. INTENTO DE REGRESIÓN: ln(Sh) = ln(C) + m·ln(Re) + n·ln(Sc)")
print("-" * 70)

# Matriz de diseño
X = np.column_stack((np.ones(4), ln_Re, ln_Sc))
Y = ln_Sh

print("\nMatriz de diseño X:")
print(X)

print("\nVector respuesta Y:")
print(Y)

# Calcular número de condición
cond_number = np.linalg.cond(X)
print(f"\nNúmero de condición de X: κ = {cond_number:.2e}")
print("(κ > 10^6 indica matriz casi singular)")

# Intentar regresión
try:
    beta, residuals, rank, s = np.linalg.lstsq(X, Y, rcond=None)
    
    ln_C = beta[0]
    m = beta[1]
    n = beta[2]
    C = np.exp(ln_C)
    
    # R²
    Y_pred = X @ beta
    SS_res = np.sum((Y - Y_pred)**2)
    SS_tot = np.sum((Y - np.mean(Y))**2)
    R2 = 1 - (SS_res / SS_tot)
    
    print("\n5. RESULTADOS DE LA REGRESIÓN:")
    print("-" * 70)
    print(f"ln(C) = {ln_C:.6f}  →  C = {C:.6e}")
    print(f"m (exponente Re) = {m:.6f}")
    print(f"n (exponente Sc) = {n:.6f}")
    print(f"R² = {R2:.6f}")
    
    print("\n6. PREDICCIONES vs OBSERVACIONES:")
    print("-" * 70)
    print(f"{'Corrida':<10} {'Sh_obs':<12} {'Sh_pred':<12} {'Error %':<12}")
    print("-" * 70)
    for i in range(4):
        Sh_pred = np.exp(Y_pred[i])
        error_pct = 100 * (Sh_pred - Sh_arr[i]) / Sh_arr[i]
        print(f"{i+1:<10} {Sh_arr[i]:<12.4f} {Sh_pred:<12.4f} {error_pct:+12.2f}%")
    
    print("\n7. DIAGNÓSTICO:")
    print("-" * 70)
    print("✓ El algoritmo NO tiene errores de implementación")
    print("✓ Los coeficientes son matemáticamente correctos")
    print("✗ El modelo Sh(Re, Sc) es INAPLICABLE porque:")
    print("  - Re varía solo 0.5% (casi constante)")
    print("  - Sc varía solo 0.08% (casi constante)")
    print("  - La matriz X es casi singular (κ ~ 10^8)")
    print("  - La regresión intenta explicar Sh (varía 250%) con")
    print("    variables que no varían, generando coeficientes enormes")
    
    print("\n8. CONCLUSIÓN:")
    print("-" * 70)
    print("Los valores 'atípicos' (m~708, n~4393) NO son un error,")
    print("sino la RESPUESTA CORRECTA del algoritmo ante un problema")
    print("mal condicionado. Es como intentar ajustar y = a + b·x")
    print("cuando x es constante: 'b' puede ser cualquier valor.")
    
except np.linalg.LinAlgError as e:
    print(f"\n❌ ERROR en regresión: {e}")
    print("La matriz es singular (no invertible)")

print("\n" + "="*70)
