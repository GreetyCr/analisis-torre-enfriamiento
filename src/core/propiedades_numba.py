import numpy as np
from numba import jit

"""
Módulo de Propiedades Termofísicas (Optimizado con Numba)
Basado en el Apéndice B de Kloppers y Kröger.
Todas las temperaturas deben estar en KELVIN.
"""

# Constante para calor latente a 0°C (273.15 K)
ifg0 = 2501600.0  # J/kg

@jit(nopython=True, cache=True)
def cpa(T):
    """
    Calcula el calor específico del aire seco a presión constante.
    
    Args:
        T: Temperatura en Kelvin [K] (float o array).
        
    Returns:
        Calor específico del aire seco [J/(kg·K)].
    """
    return 1.045356e3 - 3.161783e-1*T + 7.083814e-4*T**2 - 2.705209e-7*T**3

@jit(nopython=True, cache=True)
def pv_sat(T):
    """
    Calcula la presión de vapor de saturación del agua.
    
    Args:
        T: Temperatura en Kelvin [K].
        
    Returns:
        Presión de vapor de saturación [Pa].
    """
    z = (10.79586*(1 - 273.16/T) + 5.02808*np.log10(273.16/T)
         + 1.50474e-4*(1 - 10**(8.29692*(T/273.16 - 1)))
         + 4.2873e-4*(10**(4.76955*(1 - 273.16/T)) - 1)
         + 2.786118312)
    return 10**z

@jit(nopython=True, cache=True)
def cpv(T):
    """
    Calcula el calor específico del vapor de agua a presión constante.
    
    Args:
        T: Temperatura en Kelvin [K].
        
    Returns:
        Calor específico del vapor de agua [J/(kg·K)].
    """
    return 1.3605e3 + 2.31334*T - 2.46784e-10*T**5 + 5.91332e-13*T**6

@jit(nopython=True, cache=True)
def cpw(T):
    """
    Calcula el calor específico del agua líquida a presión constante.
    
    Args:
        T: Temperatura en Kelvin [K].
        
    Returns:
        Calor específico del agua líquida [J/(kg·K)].
    """
    return 8.15599e3 - 2.80627e1*T + 5.11283e-2*T**2 - 2.17582e-13*T**6

@jit(nopython=True, cache=True)
def ifg(T):
    """
    Calcula el calor latente de vaporización del agua.
    
    Args:
        T: Temperatura en Kelvin [K].
        
    Returns:
        Calor latente de vaporización [J/kg].
    """
    return 3.4831814e6 - 5.8627703e3*T + 12.139568*T**2 - 1.40290431e-2*T**3

@jit(nopython=True, cache=True)
def wsw(Tw, patm=101325.0):
    """
    Calcula la humedad absoluta de saturación en la superficie del agua.
    
    Args:
        Tw: Temperatura del agua en Kelvin [K].
        patm: Presión atmosférica [Pa]. Default: 101325 Pa.
        
    Returns:
        Humedad absoluta de saturación [kg vapor / kg aire seco].
    """
    pv = pv_sat(Tw)
    return 0.622 * pv / (patm - pv)

@jit(nopython=True, cache=True)
def ima_sat(Tw, patm=101325.0):
    """
    Calcula la entalpía de la mezcla aire-vapor saturada en la interfaz.
    
    Args:
        Tw: Temperatura del agua en Kelvin [K].
        patm: Presión atmosférica [Pa]. Default: 101325 Pa.
        
    Returns:
        Entalpía de saturación [J/kg aire seco].
    """
    w = wsw(Tw, patm)
    return cpa(Tw)*Tw + w*(ifg0 + cpv(Tw)*Tw)

@jit(nopython=True, cache=True)
def Lewis_factor(wsw_val, w_val):
    """
    Calcula el factor de Lewis según la correlación de Bosnjakovic.
    
    Args:
        wsw_val: Humedad de saturación [kg/kg].
        w_val: Humedad del aire [kg/kg].
        
    Returns:
        Factor de Lewis (adimensional).
    """
    ratio = (wsw_val + 0.622) / (w_val + 0.622)
    if abs(ratio - 1.0) < 1e-10:
        return 1.0
    return 0.865**0.667 * (ratio - 1) / np.log(ratio)

@jit(nopython=True, cache=True)
def mu_aire(T):
    """Viscosidad dinámica del aire seco [Pa·s]"""
    return 1.458e-6 * (T**1.5) / (T + 110.4)

@jit(nopython=True, cache=True)
def rho_aire(T, P, w):
    """Densidad del aire húmedo [kg/m³]"""
    pv = w * P / (0.62198 + w)
    pa = P - pv
    R_da = 287.058
    R_v = 461.52
    return (pa / (R_da * T)) + (pv / (R_v * T))

@jit(nopython=True, cache=True)
def D_AB(T, P):
    """Coeficiente de difusión [m²/s]"""
    D_ref = 2.5e-5
    T_ref = 298.15
    P_ref = 101325.0
    return D_ref * ((T / T_ref)**1.75) * (P_ref / P)
