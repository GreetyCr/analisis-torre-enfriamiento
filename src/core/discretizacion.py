import numpy as np
import propiedades as prop

"""
Módulo de Discretización (Ecuaciones de Poppe)
Implementa las ecuaciones (25-28) del artículo de Kloppers & Kröger.
"""

def calc_Gw_next(Gw_prev, Ga, Me_xi, wsw_a, w_a):
    """
    Ecuación 1: Balance de masa del agua.
    Gw[i,j] = Gw[i,j-1] - Ga * Meξ * (wsw - w)_a
    
    Args:
        Gw_prev: Gw[i, j-1] (celda arriba)
        Ga: Velocidad másica aire (constante)
        Me_xi: Número de Merkel local
        wsw_a: Promedio wsw en punto a
        w_a: Promedio w en punto a
    """
    return Gw_prev - Ga * Me_xi * (wsw_a - w_a)

def calc_w_next(w_prev, Me_xi, wsw_b, w_b):
    """
    Ecuación 2: Balance de humedad del aire.
    w[i,j] = w[i-1,j] + Meξ * (wsw - w)_b
    
    Args:
        w_prev: w[i-1, j] (celda izquierda)
        Me_xi: Número de Merkel local
        wsw_b: Promedio wsw en punto b
        w_b: Promedio w en punto b
    """
    return w_prev + Me_xi * (wsw_b - w_b)

def calc_ima_next(ima_prev, Me_xi, Psi_ima_b):
    """
    Ecuación 3: Balance de entalpía del aire.
    ima[i,j] = ima[i-1,j] + Meξ * Psi_ima_b
    
    Args:
        ima_prev: ima[i-1, j] (celda izquierda)
        Me_xi: Número de Merkel local
        Psi_ima_b: Término fuente promedio en punto b
    """
    return ima_prev + Me_xi * Psi_ima_b

def calc_Tw_next(Tw_prev, Ga, Gw_curr, cpw_curr, Me_xi, Psi_Tw_a):
    """
    Ecuación 4: Balance de energía del agua.
    Tw[i,j] = Tw[i,j-1] + (Ga/Gw) * Meξ * Psi_Tw_a / cpw
    
    Nota: Gw varía, usar Gw local o promedio?
    La ecuación (16) tiene Ga/Gw. En discretización (28) usa Gw local?
    Kloppers Eq (28): Tw[i,j] = Tw[i,j-1] + (Ga/cpw)*Me_xi * Psi_Tw_a
    Wait, Eq (28) in paper might be rearranged.
    Revisando QUICK_START: Tw[i,j] = Tw[i,j-1] + (Ga/Gw) * Meξ * ...
    
    Vamos a usar Gw actual de la celda si está disponible, o promedio.
    Generalmente se usa Gw[i,j] calculado previamente en el mismo paso.
    """
    return Tw_prev + (Ga / Gw_curr) * Me_xi * Psi_Tw_a / cpw_curr

def calc_Psi_ima(ima_sw, ima, wsw, w, Lef, iv):
    """
    Calcula el término Ψima (potencial de transferencia de entalpía).
    Ψima = (ima_sw - ima) + (Lef - 1) * [ima_sw - ima - iv*(wsw - w)]
    """
    return (ima_sw - ima) + (Lef - 1.0) * (ima_sw - ima - iv * (wsw - w))

def calc_Psi_Tw(wsw, w, cpw, Tw, ima_sw, ima, Lef, iv):
    """
    Calcula el término ΨTw (potencial de transferencia de temperatura agua).
    ΨTw = (wsw - w)*cpw*Tw - (ima_sw - ima) - (Lef - 1)*[ima_sw - ima - (wsw - w)*iv]
    
    Nota: Tw debe estar en Kelvin.
    """
    term1 = (wsw - w) * cpw * Tw
    term2 = (ima_sw - ima)
    term3 = (Lef - 1.0) * (ima_sw - ima - (wsw - w) * iv)
    return term1 - term2 - term3
