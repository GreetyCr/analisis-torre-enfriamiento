import os
import json
from datetime import datetime
import numpy as np

class SimulationLogger:
    """
    Clase para registrar y guardar resultados de simulación.
    """
    
    def __init__(self, base_dir="resultados"):
        self.base_dir = base_dir
        os.makedirs(base_dir, exist_ok=True)
        self.logs = []
        
    def log(self, message, level="INFO"):
        """Agrega un mensaje al log."""
        timestamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
        log_entry = f"[{timestamp}] [{level}] {message}"
        self.logs.append(log_entry)
        print(log_entry)
        
    def save_run_results(self, corrida_num, results, campos=None):
        """
        Guarda los resultados de una corrida.
        
        Args:
            corrida_num: Número de corrida (1-4)
            results: Diccionario con resultados (Me_xi, Me_global, Tw_out, etc.)
            campos: Diccionario opcional con campos 2D (Tw, w, ima, Gw)
        """
        run_dir = os.path.join(self.base_dir, f"corrida_{corrida_num}")
        os.makedirs(run_dir, exist_ok=True)
        
        # Guardar resultados escalares
        results_file = os.path.join(run_dir, "resultados.json")
        # Convertir numpy types a Python types para JSON
        results_json = {}
        for key, val in results.items():
            if isinstance(val, (np.integer, np.floating)):
                results_json[key] = float(val)
            elif isinstance(val, bool):
                results_json[key] = val
            else:
                results_json[key] = val
        
        with open(results_file, 'w') as f:
            json.dump(results_json, f, indent=2)
        
        self.log(f"Resultados de Corrida {corrida_num} guardados en {results_file}")
        
        # Guardar campos 2D si se proporcionan
        if campos is not None:
            for nombre, campo in campos.items():
                campo_file = os.path.join(run_dir, f"{nombre}.npy")
                np.save(campo_file, campo)
            self.log(f"Campos 2D guardados en {run_dir}")
    
    def save_log(self, filename="simulation.log"):
        """Guarda el log completo en un archivo."""
        log_file = os.path.join(self.base_dir, filename)
        with open(log_file, 'w') as f:
            f.write('\n'.join(self.logs))
        print(f"\nLog guardado en: {log_file}")
        
    def print_summary(self, all_results):
        """Imprime un resumen de todas las corridas."""
        print("\n" + "="*60)
        print("RESUMEN DE CALIBRACIÓN")
        print("="*60)
        for corrida_num, res in all_results.items():
            if res.get('converged', False):
                print(f"\nCorrida {corrida_num}:")
                print(f"  Me_xi:      {res['Me_xi']:.6f}")
                print(f"  Me_global:  {res['Me_global']:.4f}")
                print(f"  Tw_out:     {res['Tw_out']:.2f} K ({res['Tw_out']-273.15:.2f} °C)")
                print(f"  Error:      {res['error']:.4f} K ({res['error']:.4f} °C)")
                print(f"  Iteraciones GS: {res.get('n_iter_gs', 'N/A')}")
            else:
                print(f"\nCorrida {corrida_num}: NO CONVERGIÓ")
        print("="*60 + "\n")
