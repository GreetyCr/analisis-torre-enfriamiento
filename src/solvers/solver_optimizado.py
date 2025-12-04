import numpy as np
from malla import Malla
import propiedades_numba as prop
from solver_kernel import gauss_seidel_kernel
from logger import SimulationLogger

class SolverPoppe:
    def __init__(self, geometria, datos_operacion, logger=None):
        """
        Inicializa el solver.
        
        Args:
            geometria (dict): {'Lx': float, 'Lz': float, 'Ly': float, 'afi': float}
            datos_operacion (dict): {'V_dot_a': float, 'patm': float}
            logger (SimulationLogger): Logger opcional para guardar resultados
        """
        self.geo = geometria
        self.op = datos_operacion
        self.logger = logger if logger is not None else SimulationLogger()
        
        # Calcular áreas
        self.Aa = self.geo['Lz'] * self.geo['Ly']
        self.Aw = self.geo['Lx'] * self.geo['Ly']
        
        # Malla (se inicializa en solve_run)
        self.malla = None

    def _preprocesar(self, datos_corrida):
        """
        Calcula condiciones de entrada basadas en la corrida.
        """
        Ta_i_K = datos_corrida['Ta_i'] + 273.15
        Tw_i_K = datos_corrida['Tw_i'] + 273.15
        phi_i = datos_corrida['phi_i']
        V_dot_w = datos_corrida['V_dot_w']
        patm = self.op['patm']
        
        # Propiedades aire entrada
        pv_i = (phi_i / 100.0) * prop.pv_sat(Ta_i_K)
        w_i = 0.622 * pv_i / (patm - pv_i)
        ima_i = prop.cpa(Ta_i_K)*Ta_i_K + w_i*(prop.ifg0 + prop.cpv(Ta_i_K)*Ta_i_K)
        
        # Densidad aire seco entrada (para Ga)
        Rda = 287.055
        rho_da = (patm - pv_i) / (Rda * Ta_i_K)
        
        # Velocidades másicas
        Ga = rho_da * (self.op['V_dot_a'] / self.Aa)
        m_dot_w = 998.0 * V_dot_w
        Gw_i = m_dot_w / self.Aw
        
        return {
            'w_i': w_i,
            'ima_i': ima_i,
            'Tw_i': Tw_i_K,
            'Gw_i': Gw_i,
            'Ga': Ga,
            'Tw_o_target': datos_corrida['Tw_o'] + 273.15
        }

    def _gauss_seidel(self, Me_xi, conds, max_iter=10000, tol=1e-5, alpha=0.3):
        """
        Resuelve el campo 2D para un Me_xi dado usando kernel optimizado.
        """
        Nx, Nz = self.malla.Nx, self.malla.Nz
        Ga = conds['Ga']
        patm = self.op['patm']
        
        # Llamar al kernel optimizado con Numba
        converged, n_iter, residuo = gauss_seidel_kernel(
            self.malla.Tw, self.malla.w, self.malla.ima, self.malla.Gw,
            Me_xi, Ga, patm, Nx, Nz, alpha, max_iter, tol
        )
        
        if converged:
            self.logger.log(f"  GS converged at iter {n_iter}, residuo={residuo:.2e}")
        else:
            self.logger.log(f"  GS NOT converged after {max_iter} iters, residuo={residuo:.2e}", level="WARN")
        
        return converged, n_iter

    def solve_run(self, datos_corrida, Nx=40, Nz=80, alpha=0.3, max_iter_gs=10000, tol_gs=1e-5):
        """
        Ejecuta la simulación para una corrida experimental.
        
        Args:
            datos_corrida: Diccionario con datos de la corrida
            Nx, Nz: Dimensiones de malla
            alpha: Factor de sub-relajación
            max_iter_gs: Máximo de iteraciones Gauss-Seidel
            tol_gs: Tolerancia Gauss-Seidel
        """
        self.logger.log(f"Iniciando simulación con malla {Nx}x{Nz}")
        
        # 1. Preprocesar
        conds = self._preprocesar(datos_corrida)
        self.logger.log(f"Condiciones: Ga={conds['Ga']:.4f}, Gw_i={conds['Gw_i']:.4f}, w_i={conds['w_i']:.5f}")
        
        # 2. Inicializar Malla
        self.malla = Malla(Nx, Nz)
        self.malla.set_frontera_agua(conds['Tw_i'], conds['Gw_i'])
        self.malla.set_frontera_aire(conds['w_i'], conds['ima_i'])
        
        # Inicializar campo interior con gradientes razonables
        Tw_guess = np.linspace(conds['Tw_i'], conds['Tw_o_target'], Nz+2)
        for j in range(Nz+2):
            self.malla.Tw[:, j] = Tw_guess[j]
        
        for j in range(Nz+2):
            self.malla.Gw[:, j] = conds['Gw_i'] * (1.0 - 0.02 * j / (Nz+1))
        
        w_gain = 0.005
        ima_gain = 20000
        w_guess = np.linspace(conds['w_i'], conds['w_i'] + w_gain, Nx+2)
        ima_guess = np.linspace(conds['ima_i'], conds['ima_i'] + ima_gain, Nx+2)
        
        for i in range(Nx+2):
            self.malla.w[i, :] = w_guess[i]
            self.malla.ima[i, :] = ima_guess[i]
        
        # Restaurar condiciones de frontera exactas
        self.malla.set_frontera_agua(conds['Tw_i'], conds['Gw_i'])
        self.malla.set_frontera_aire(conds['w_i'], conds['ima_i'])
        
        # 3. Bisección para Me_xi
        Me_min, Me_max = 0.001, 2.0
        target_Tw = conds['Tw_o_target']
        
        self.logger.log(f"Iniciando bisección (target Tw_out={target_Tw:.2f} K = {target_Tw-273.15:.2f} °C)")
        
        for it_bis in range(100):  # Aumentado a 100 iteraciones para robustez
            Me_xi = 0.5 * (Me_min + Me_max)
            
            # Resolver campo 2D
            converged, it_gs = self._gauss_seidel(Me_xi, conds, max_iter=max_iter_gs, tol=tol_gs, alpha=alpha)
            
            # Calcular Tw salida
            Tw_out = self.malla.get_promedios_salida()
            error = Tw_out - target_Tw
            
            self.logger.log(f"Bisección {it_bis}: Me={Me_xi:.5f}, Tw_out={Tw_out:.2f} K ({Tw_out-273.15:.2f}°C), Error={error:.4f} K")
            
            if abs(error) < 0.2:  # Tolerancia relajada a 0.2 K por ruido numérico
                # Calcular Me global
                Gw_avg = np.mean(self.malla.Gw[2:Nx+2, 2:Nz+2])
                Me_global = Nz * (conds['Ga'] / Gw_avg) * Me_xi
                
                self.logger.log(f"CONVERGIÓ: Me_xi={Me_xi:.6f}, Me_global={Me_global:.4f}", level="SUCCESS")
                
                return {
                    'Me_xi': Me_xi,
                    'Me_global': Me_global,
                    'Tw_out': Tw_out,
                    'error': error,
                    'converged': True,
                    'n_iter_gs': it_gs,
                    'n_iter_bis': it_bis
                }
            
            if error > 0:
                Me_min = Me_xi
            else:
                Me_max = Me_xi
        
        self.logger.log("Bisección NO convergió en 100 iteraciones", level="ERROR")
        return {'converged': False}
