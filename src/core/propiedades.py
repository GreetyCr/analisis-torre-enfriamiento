import numpy as np

"""
Módulo de Propiedades Termofísicas
Basado en el Apéndice B de Kloppers y Kröger.
Todas las temperaturas deben estar en KELVIN.
"""

def cpa(T):
    """
    Calcula el calor específico del aire seco a presión constante.
    
    Args:
        T (float or np.array): Temperatura en Kelvin [K].
        
    Returns:
        float or np.array: Calor específico del aire seco [J/(kg·K)].
    """
    return 1.045356e3 - 3.161783e-1*T + 7.083814e-4*T**2 - 2.705209e-7*T**3

def pv_sat(T):
    """
    Calcula la presión de vapor de saturación del agua.
    
    Args:
        T (float or np.array): Temperatura en Kelvin [K].
        
    Returns:
        float or np.array: Presión de vapor de saturación [Pa].
    """
    # Ecuación de Hyland y Wexler (o similar según Kloppers)
    z = (10.79586*(1 - 273.16/T) + 5.02808*np.log10(273.16/T)
         + 1.50474e-4*(1 - 10**(8.29692*(T/273.16 - 1)))
         + 4.2873e-4*(10**(4.76955*(1 - 273.16/T)) - 1)
         + 2.786118312)
    return 10**z

def cpv(T):
    """
    Calcula el calor específico del vapor de agua a presión constante.
    
    Args:
        T (float or np.array): Temperatura en Kelvin [K].
        
    Returns:
        float or np.array: Calor específico del vapor de agua [J/(kg·K)].
    """
    return 1.3605e3 + 2.31334*T - 2.46784e-10*T**5 + 5.91332e-13*T**6

def cpw(T):
    """
    Calcula el calor específico del agua líquida a presión constante.
    
    Args:
        T (float or np.array): Temperatura en Kelvin [K].
        
    Returns:
        float or np.array: Calor específico del agua líquida [J/(kg·K)].
    """
    return 8.15599e3 - 2.80627e1*T + 5.11283e-2*T**2 - 2.17582e-13*T**6

def ifg(T):
    """
    Calcula el calor latente de vaporización del agua.
    
    Args:
        T (float or np.array): Temperatura en Kelvin [K].
        
    Returns:
        float or np.array: Calor latente de vaporización [J/kg].
    """
    return 3.4831814e6 - 5.8627703e3*T + 12.139568*T**2 - 1.40290431e-2*T**3

# Constante para calor latente a 0°C (273.15 K) usada en ima_sat según prompt
ifg0 = 2501600.0  # J/kg

def wsw(Tw, patm=101325.0):
    """
    Calcula la humedad absoluta de saturación en la superficie del agua.
    
    Args:
        Tw (float or np.array): Temperatura del agua en Kelvin [K].
        patm (float): Presión atmosférica [Pa]. Default: 101325 Pa.
        
    Returns:
        float or np.array: Humedad absoluta de saturación [kg vapor / kg aire seco].
    """
    pv = pv_sat(Tw)
    return 0.622 * pv / (patm - pv)

def ima_sat(Tw, patm=101325.0):
    """
    Calcula la entalpía de la mezcla aire-vapor saturada en la interfaz.
    
    Args:
        Tw (float or np.array): Temperatura del agua en Kelvin [K].
        patm (float): Presión atmosférica [Pa]. Default: 101325 Pa.
        
    Returns:
        float or np.array: Entalpía de saturación [J/kg aire seco].
    """
    w = wsw(Tw, patm)
    # Nota: El prompt usa ifg0 + cpv(Tw)*Tw. 
    # Es importante verificar si Tw aquí es en Celsius o Kelvin para el término cpv*Tw.
    # Dado que cpv(T) toma T en Kelvin, el término cpv(Tw)*Tw implica Tw en Kelvin.
    # Sin embargo, la formulación estándar de entalpía suele referirse a 0°C.
    # Si ifg0 es a 0°C, entonces el término sensible del vapor debería ser cpv * T_celsius?
    # REVISIÓN: El prompt dice "TODO en KELVIN internamente".
    # La fórmula dada es: cpa(Tw)*Tw + w*(ifg0 + cpv(Tw)*Tw)
    # Si Tw es Kelvin (~300), entonces cpv*Tw es grande.
    # ifg0 es ~2.5e6.
    # Vamos a seguir la fórmula LITERAL del prompt.
    return cpa(Tw)*Tw + w*(ifg0 + cpv(Tw)*Tw)

def Lewis_factor(wsw_val, w_val):
    """
    Calcula el factor de Lewis según la correlación de Bosnjakovic.
    
    Args:
        wsw_val (float or np.array): Humedad de saturación [kg/kg].
        w_val (float or np.array): Humedad del aire [kg/kg].
        
    Returns:
        float or np.array: Factor de Lewis (adimensional).
    """
    ratio = (wsw_val + 0.622) / (w_val + 0.622)
    # Evitar división por cero o log(1) si wsw == w
    # En simulación numérica wsw > w generalmente (evaporación).
    # Si ratio es muy cercano a 1, usar límite o L'Hopital, pero aquí implementamos directo.
    # Se asume que wsw != w para evitar warning, o numpy manejará inf/nan.
    return 0.865**0.667 * (ratio - 1) / np.log(ratio)

def mu_aire(T):
    """
    Calcula la viscosidad dinámica del aire seco.
    
    Args:
        T (float): Temperatura en Kelvin [K].
        
    Returns:
        float: Viscosidad dinámica [Pa·s].
    """
    # Correlación de Sutherland o similar para aire
    # Ref: Tsilingiris (2008) o estándar
    # mu = 1.458e-6 * T^1.5 / (T + 110.4)
    return 1.458e-6 * (T**1.5) / (T + 110.4)

def rho_aire(T, P, w):
    """
    Calcula la densidad del aire húmedo (mezcla gas ideal).
    
    Args:
        T (float): Temperatura en Kelvin [K].
        P (float): Presión total [Pa].
        w (float): Humedad absoluta [kg/kg].
        
    Returns:
        float: Densidad [kg/m³].
    """
    # R_aire_seco = 287.058 J/(kg·K)
    # R_vapor = 461.52 J/(kg·K)
    # rho = (1+w) / (Ra*T + w*Rv*T) * P ??? No, más simple:
    # rho = (1+w) * P / (R_da * T * (1 + 1.6078*w))
    # Donde 1.6078 = R_da / R_v ? No, Mw_aire / Mw_vapor = 28.97 / 18.015 = 1.608
    
    # rho_da = (P - pv) / (R_da * T)
    # rho_v = pv / (R_v * T)
    # rho = rho_da + rho_v
    
    # w = 0.622 * pv / (P - pv)  => pv = w * P / (0.622 + w)
    
    pv = w * P / (0.62198 + w)
    pa = P - pv
    
    R_da = 287.058
    R_v = 461.52
    
    rho = (pa / (R_da * T)) + (pv / (R_v * T))
    return rho

def D_AB(T, P):
    """
    Calcula el coeficiente de difusión binaria vapor de agua - aire.
    
    Args:
        T (float): Temperatura en Kelvin [K].
        P (float): Presión total [Pa].
        
    Returns:
        float: Coeficiente de difusión [m²/s].
    """
    # Correlación de Fuller, Schettler y Giddings o similar
    # D_AB = D_ref * (T/T_ref)^1.75 * (P_ref/P)
    # D_ref ≈ 2.5e-5 m²/s @ 298.15 K, 1 atm
    
    D_ref = 2.5e-5
    T_ref = 298.15
    P_ref = 101325.0
    
    return D_ref * ((T / T_ref)**1.75) * (P_ref / P)
