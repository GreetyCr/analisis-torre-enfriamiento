import json
import numpy as np
import sys
import os
# Agregar directorio padre al path para importar módulos
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solver import SolverPoppe

def test_corrida_1():
    print("Cargando datos...", flush=True)
    # Cargar datos
    with open('datos/corridas_experimentales.json', 'r') as f:
        datos = json.load(f)
    
    corrida1 = datos['1']
    
    # Geometría (del enunciado)
    geo = {
        'Lx': 0.78,
        'Lz': 0.80,
        'Ly': 0.70,
        'afi': 200.0
    }
    
    # Operación (del enunciado)
    op = {
        'V_dot_a': 3.4,
        'patm': 101325.0
    }
    
    print("Iniciando simulación Corrida 1...", flush=True)
    solver = SolverPoppe(geo, op)
    print("Solver instanciado.", flush=True)
    # Reducir malla para debug ultra-rápido
    res = solver.solve_run(corrida1, Nx=5, Nz=10)
    
    if res['converged']:
        print("\n=== RESULTADOS CORRIDA 1 ===")
        print(f"Me_xi: {res['Me_xi']:.6f}")
        print(f"Me_global: {res['Me_global']:.4f}")
        print(f"Tw_out calc: {res['Tw_out']:.2f} K")
        print(f"Error: {res['error']:.4f} K")
        
        # Validaciones básicas
        assert abs(res['error']) < 0.1, "Error de temperatura > 0.1 K"
        assert 0.5 < res['Me_global'] < 2.5, "Me global fuera de rango típico"
        print("✅ Test Corrida 1 PASÓ")
    else:
        print("❌ Test Corrida 1 FALLÓ (No convergió)")
        exit(1)

if __name__ == "__main__":
    print("Main block started", flush=True)
    test_corrida_1()
