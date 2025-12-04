import json
import numpy as np
import sys
import os
import time

# Agregar directorio actual al path
sys.path.insert(0, os.path.abspath('.'))

from solver_optimizado import SolverPoppe
from logger import SimulationLogger

def run_calibration():
    # Crear logger
    logger = SimulationLogger(base_dir="resultados")
    logger.log("="*60)
    logger.log("INICIANDO FASE 3: CALIBRACIÓN (4 CORRIDAS)")
    logger.log("="*60)
    
    # Cargar datos
    with open('datos/corridas_experimentales.json', 'r') as f:
        datos = json.load(f)
    
    # Geometría (constante para todas)
    geo = {
        'Lx': 0.78,
        'Lz': 0.80,
        'Ly': 0.70,
        'afi': 200.0
    }
    
    # Operación (constante para todas)
    op = {
        'V_dot_a': 3.4,
        'patm': 101325.0
    }
    
    solver = SolverPoppe(geo, op, logger=logger)
    
    resultados_resumen = {}
    
    # Ejecutar las 4 corridas
    for corrida_id in ['1', '2', '3', '4']:
        logger.log(f"\n" + "-"*40)
        logger.log(f"PROCESANDO CORRIDA {corrida_id}")
        logger.log("-"*40)
        
        datos_corrida = datos[corrida_id]
        start_time = time.time()
        
        # Ejecutar solver (Malla 40x80, alpha=0.05 para estabilidad, 30000 iteraciones GS)
        res = solver.solve_run(datos_corrida, Nx=40, Nz=80, alpha=0.05, max_iter_gs=30000, tol_gs=1e-6)
        
        elapsed_time = time.time() - start_time
        res['elapsed_time'] = elapsed_time
        
        if res['converged']:
            logger.log(f"✅ Corrida {corrida_id} CONVERGIÓ en {elapsed_time:.2f} s")
            
            # Guardar resultados detallados
            campos = {
                'Tw': solver.malla.Tw,
                'w': solver.malla.w,
                'ima': solver.malla.ima,
                'Gw': solver.malla.Gw
            }
            logger.save_run_results(f"calibracion_{corrida_id}", res, campos=campos)
            
            # Agregar a resumen
            resultados_resumen[corrida_id] = {
                'Me_xi': res['Me_xi'],
                'Me_global': res['Me_global'],
                'Tw_out_exp': datos_corrida['Tw_o'],
                'Tw_out_calc': res['Tw_out'] - 273.15,
                'error': res['error'],
                'converged': True
            }
        else:
            logger.log(f"❌ Corrida {corrida_id} NO CONVERGIÓ", level="ERROR")
            resultados_resumen[corrida_id] = {'converged': False}
            
    # Guardar resumen final
    with open('resultados/calibracion_summary.json', 'w') as f:
        json.dump(resultados_resumen, f, indent=2)
        
    logger.log("\n" + "="*60)
    logger.log("CALIBRACIÓN COMPLETADA")
    logger.log("="*60)
    
    # Imprimir tabla resumen
    print("\nRESUMEN DE CALIBRACIÓN:")
    print(f"{'Corrida':<10} {'Me_xi':<12} {'Me_global':<12} {'Tw_out(C)':<12} {'Error(K)':<12} {'Estado':<10}")
    print("-" * 70)
    for cid, r in resultados_resumen.items():
        if r['converged']:
            print(f"{cid:<10} {r['Me_xi']:.6f}     {r['Me_global']:.4f}       {r['Tw_out_calc']:.2f}        {r['error']:.4f}       OK")
        else:
            print(f"{cid:<10} {'-':<12} {'-':<12} {'-':<12} {'-':<12} FALLÓ")
            
    logger.save_log("calibracion.log")

if __name__ == "__main__":
    run_calibration()
