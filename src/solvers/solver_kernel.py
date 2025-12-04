import numpy as np
from numba import jit
import propiedades_numba as prop

"""
Núcleo optimizado del solver con Numba JIT.
Contiene el bucle interno de Gauss-Seidel compilado para máxima velocidad.
"""

@jit(nopython=True, cache=True)
def gauss_seidel_kernel(Tw, w, ima, Gw, Me_xi, Ga, patm, Nx, Nz, alpha, max_iter, tol):
    """
    Núcleo del bucle de Gauss-Seidel optimizado con Numba.
    
    Args:
        Tw, w, ima, Gw: Arrays 2D de campos (Nx+2, Nz+2)
        Me_xi: Número de Merkel local
        Ga: Velocidad másica del aire
        patm: Presión atmosférica
        Nx, Nz: Dimensiones de malla
        alpha: Factor de sub-relajación
        max_iter: Máximo de iteraciones
        tol: Tolerancia de convergencia
        
    Returns:
        converged (bool), n_iter (int), residuo_final (float)
    """
    
    for k in range(max_iter):
        # Guardar estado anterior para calcular residuo
        Tw_old = Tw.copy()
        
        # Barrido 2D
        for j in range(2, Nz+2):
            for i in range(2, Nx+2):
                # Propiedades locales
                T_curr = Tw[i,j]
                w_curr = w[i,j]
                ima_curr = ima[i,j]
                
                wsw_local = prop.wsw(T_curr, patm)
                ima_sw_local = prop.ima_sat(T_curr, patm)
                iv_local = prop.ifg0 + prop.cpv(T_curr)*T_curr
                Lef_local = 1.0  # Simplificación temporal
                cpw_local = prop.cpw(T_curr)
                
                # Propiedades en (i, j-1) [Up]
                T_up = Tw[i,j-1]
                w_up = w[i,j-1]
                ima_up = ima[i,j-1]
                wsw_up = prop.wsw(T_up, patm)
                ima_sw_up = prop.ima_sat(T_up, patm)
                iv_up = prop.ifg0 + prop.cpv(T_up)*T_up
                Lef_up = 1.0
                cpw_up = prop.cpw(T_up)
                
                # Propiedades en (i-1, j) [Left]
                T_left = Tw[i-1,j]
                w_left = w[i-1,j]
                ima_left = ima[i-1,j]
                wsw_left = prop.wsw(T_left, patm)
                ima_sw_left = prop.ima_sat(T_left, patm)
                iv_left = prop.ifg0 + prop.cpv(T_left)*T_left
                Lef_left = 1.0
                
                # Calcular términos Psi
                # Psi_ima
                Psi_ima_curr = (ima_sw_local - ima_curr) + (Lef_local - 1.0) * (ima_sw_local - ima_curr - iv_local*(wsw_local - w_curr))
                Psi_ima_left = (ima_sw_left - ima_left) + (Lef_left - 1.0) * (ima_sw_left - ima_left - iv_left*(wsw_left - w_left))
                
                # Psi_Tw
                Psi_Tw_curr = (wsw_local - w_curr)*cpw_local*T_curr - (ima_sw_local - ima_curr) - (Lef_local - 1.0)*(ima_sw_local - ima_curr - (wsw_local - w_curr)*iv_local)
                Psi_Tw_up = (wsw_up - w_up)*cpw_up*T_up - (ima_sw_up - ima_up) - (Lef_up - 1.0)*(ima_sw_up - ima_up - (wsw_up - w_up)*iv_up)
                
                # Promedios
                diff_w_curr = wsw_local - w_curr
                diff_w_up = wsw_up - w_up
                wsw_minus_w_a = 0.5 * (diff_w_curr + diff_w_up)
                
                diff_w_left = wsw_left - w_left
                wsw_minus_w_b = 0.5 * (diff_w_curr + diff_w_left)
                
                Psi_ima_b = 0.5 * (Psi_ima_curr + Psi_ima_left)
                
                # Psi_Tw_a normalizado
                Gw_curr = Gw[i,j]
                Gw_up = Gw[i,j-1]
                
                # Evitar división por cero
                if abs(Gw_curr) < 1e-10:
                    Gw_curr = 1e-10
                if abs(Gw_up) < 1e-10:
                    Gw_up = 1e-10
                
                term_curr = Psi_Tw_curr / (cpw_local * Gw_curr)
                term_up = Psi_Tw_up / (cpw_up * Gw_up)
                Psi_Tw_a_weighted = 0.5 * (term_curr + term_up)
                
                # Actualizar variables con sub-relajación
                # 1. Gw
                Gw_new = Gw_up - Ga * Me_xi * wsw_minus_w_a
                Gw[i,j] = alpha * Gw_new + (1-alpha) * Gw[i,j]
                
                # 2. w
                w_new = w_left + Me_xi * wsw_minus_w_b
                w[i,j] = alpha * w_new + (1-alpha) * w[i,j]
                
                # 3. ima
                ima_new = ima_left + Me_xi * Psi_ima_b
                ima[i,j] = alpha * ima_new + (1-alpha) * ima[i,j]
                
                # 4. Tw
                # CORRECCIÓN: Invertir signo para que el agua se ENFRÍE
                Tw_new = T_up - Ga * Me_xi * Psi_Tw_a_weighted
                
                # Clip para estabilidad
                if Tw_new < 270.0:
                    Tw_new = 270.0
                elif Tw_new > 350.0:
                    Tw_new = 350.0
                
                Tw[i,j] = alpha * Tw_new + (1-alpha) * Tw[i,j]
        
        # Calcular residuo
        max_residuo = 0.0
        for i in range(Nx+2):
            for j in range(Nz+2):
                denom = abs(Tw_old[i,j])
                if denom < 1e-10:
                    denom = 1.0
                residuo_local = abs(Tw[i,j] - Tw_old[i,j]) / denom
                if residuo_local > max_residuo:
                    max_residuo = residuo_local
        
        if max_residuo < tol:
            return True, k, max_residuo
    
    return False, max_iter, max_residuo
