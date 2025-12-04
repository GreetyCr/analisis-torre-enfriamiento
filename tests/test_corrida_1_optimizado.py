import json
import numpy as np
import sys
import os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from solver_optimizado import SolverPoppe
from logger import SimulationLogger

def test_corrida_1():
    # Crear logger
    logger = SimulationLogger(base_dir="resultados")
    logger.log("="*60)
    logger.log("TEST CORRIDA 1 - OPTIMIZADO CON NUMBA")
    logger.log("="*60)
    
    # Cargar datos
    with open('datos/corridas_experimentales.json', 'r') as f:
        datos = json.load(f)
    
    corrida1 = datos['1']
    
    # Geometría
    geo = {
        'Lx': 0.78,
        'Lz': 0.80,
        'Ly': 0.70,
        'afi': 200.0
    }
    
    # Operación
    op = {
        'V_dot_a': 3.4,
        'patm': 101325.0
    }
    
    logger.log("Creando solver...")
    solver = SolverPoppe(geo, op, logger=logger)
    
    # Ejecutar con malla pequeña primero para validar
    logger.log("\n--- PRUEBA CON MALLA PEQUEÑA (10x20) ---")
    res_small = solver.solve_run(corrida1, Nx=10, Nz=20, alpha=0.05, max_iter_gs=30000, tol_gs=1e-6)
    
    if res_small['converged']:
        logger.log("\n✅ Malla pequeña CONVERGIÓ")
        logger.log(f"  Me_xi: {res_small['Me_xi']:.6f}")
        logger.log(f"  Me_global: {res_small['Me_global']:.4f}")
        logger.log(f"  Tw_out: {res_small['Tw_out']:.2f} K ({res_small['Tw_out']-273.15:.2f} °C)")
        logger.log(f"  Error: {res_small['error']:.4f} K")
        
        # Guardar resultados
        campos_small = {
            'Tw': solver.malla.Tw,
            'w': solver.malla.w,
            'ima': solver.malla.ima,
            'Gw': solver.malla.Gw
        }
        logger.save_run_results(1, res_small, campos=campos_small)
        
        # Intentar con malla completa si la pequeña funcionó
        logger.log("\n--- PRUEBA CON MALLA COMPLETA (40x80) ---")
        res_full = solver.solve_run(corrida1, Nx=40, Nz=80, alpha=0.3)
        
        if res_full['converged']:
            logger.log("\n✅✅ Malla completa CONVERGIÓ")
            logger.log(f"  Me_xi: {res_full['Me_xi']:.6f}")
            logger.log(f"  Me_global: {res_full['Me_global']:.4f}")
            logger.log(f"  Tw_out: {res_full['Tw_out']:.2f} K ({res_full['Tw_out']-273.15:.2f} °C)")
            logger.log(f"  Error: {res_full['error']:.4f} K")
            
            # Guardar resultados de malla completa
            campos_full = {
                'Tw': solver.malla.Tw,
                'w': solver.malla.w,
                'ima': solver.malla.ima,
                'Gw': solver.malla.Gw
            }
            logger.save_run_results("1_full", res_full, campos=campos_full)
        else:
            logger.log("❌ Malla completa NO convergió", level="ERROR")
    else:
        logger.log("❌ Malla pequeña NO convergió", level="ERROR")
        return 1
    
    # Guardar log
    logger.save_log("test_corrida_1.log")
    
    logger.log("\n" + "="*60)
    logger.log("TEST COMPLETADO")
    logger.log("="*60)
    
    return 0

if __name__ == "__main__":
    exit(test_corrida_1())
