import numpy as np
from malla import Malla
import propiedades as prop
import discretizacion as disc

class SolverPoppe:
    def __init__(self, geometria, datos_operacion):
        """
        Inicializa el solver.
        
        Args:
            geometria (dict): {'Lx': float, 'Lz': float, 'Ly': float, 'afi': float}
            datos_operacion (dict): {'V_dot_a': float, 'patm': float}
        """
        self.geo = geometria
        self.op = datos_operacion
        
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
        m_dot_w = 998.0 * V_dot_w # Asumiendo rho_w constante para flujo másico entrada
        Gw_i = m_dot_w / self.Aw
        
        return {
            'w_i': w_i,
            'ima_i': ima_i,
            'Tw_i': Tw_i_K,
            'Gw_i': Gw_i,
            'Ga': Ga,
            'Tw_o_target': datos_corrida['Tw_o'] + 273.15
        }

    def _gauss_seidel(self, Me_xi, conds, max_iter=10000, tol=1e-5):
        """
        Resuelve el campo 2D para un Me_xi dado.
        """
        Nx, Nz = self.malla.Nx, self.malla.Nz
        Ga = conds['Ga']
        patm = self.op['patm']
        
        # Inicializar campos (opcional: reiniciar o usar anterior como guess)
        # Aquí usamos los valores actuales de la malla como guess
        
        for k in range(max_iter):
            if k % 100 == 0 and k < 500:  # Primeras 5 iteraciones
                print(f"  GS iter {k}/{max_iter}", flush=True)
            max_residuo = 0.0
            
            # Copia para residuo (solo Tw para simplificar chequeo)
            Tw_old = self.malla.Tw.copy()
            
            # Barrido
            # i: aire (horizontal), j: agua (vertical)
            # Índices malla: 1..Nx+1, 1..Nz+1.
            # Bucle cálculo: i=2..Nx+1, j=2..Nz+1
            
            # Optimización: Precalcular propiedades si es posible, pero dependen de T local.
            # Gauss-Seidel: usar valores más recientes.
            
            for j in range(2, Nz+2): # Agua baja (j aumenta)
                for i in range(2, Nx+2): # Aire avanza (i aumenta)
                    
                    # Nodos previos
                    # Agua viene de j-1
                    # Aire viene de i-1
                    
                    # Propiedades en nodo actual (usando guess anterior)
                    T_curr = self.malla.Tw[i,j]
                    w_curr = self.malla.w[i,j]
                    ima_curr = self.malla.ima[i,j]
                    
                    # Propiedades termofísicas locales
                    wsw_local = prop.wsw(T_curr, patm)
                    ima_sw_local = prop.ima_sat(T_curr, patm)
                    iv_local = prop.ifg0 + prop.cpv(T_curr)*T_curr # Entalpía vapor a T_curr
                    # SIMPLIFICACIÓN TEMPORAL: Lef = 1 para estabilidad
                    Lef_local = 1.0  # prop.Lewis_factor(wsw_local, w_curr)
                    cpw_local = prop.cpw(T_curr)
                    
                    # Nodos vecinos (Up y Left)
                    # Necesitamos promedios en a (vertical) y b (horizontal)
                    # Punto a: entre (i,j) y (i,j-1)
                    # Punto b: entre (i,j) y (i-1,j)
                    
                    # Propiedades en (i, j-1) [Up]
                    T_up = self.malla.Tw[i,j-1]
                    w_up = self.malla.w[i,j-1]
                    ima_up = self.malla.ima[i,j-1]
                    wsw_up = prop.wsw(T_up, patm)
                    ima_sw_up = prop.ima_sat(T_up, patm)
                    iv_up = prop.ifg0 + prop.cpv(T_up)*T_up
                    Lef_up = 1.0  # prop.Lewis_factor(wsw_up, w_up)
                    cpw_up = prop.cpw(T_up)
                    
                    # Propiedades en (i-1, j) [Left]
                    T_left = self.malla.Tw[i-1,j]
                    w_left = self.malla.w[i-1,j]
                    ima_left = self.malla.ima[i-1,j]
                    wsw_left = prop.wsw(T_left, patm)
                    ima_sw_left = prop.ima_sat(T_left, patm)
                    iv_left = prop.ifg0 + prop.cpv(T_left)*T_left
                    Lef_left = 1.0  # prop.Lewis_factor(wsw_left, w_left)
                    # cpw_left no se usa para promedios de aire
                    
                    # Calcular términos Psi
                    Psi_ima_curr = disc.calc_Psi_ima(ima_sw_local, ima_curr, wsw_local, w_curr, Lef_local, iv_local)
                    Psi_ima_left = disc.calc_Psi_ima(ima_sw_left, ima_left, wsw_left, w_left, Lef_left, iv_left)
                    
                    Psi_Tw_curr = disc.calc_Psi_Tw(wsw_local, w_curr, cpw_local, T_curr, ima_sw_local, ima_curr, Lef_local, iv_local)
                    Psi_Tw_up = disc.calc_Psi_Tw(wsw_up, w_up, cpw_up, T_up, ima_sw_up, ima_up, Lef_up, iv_up)
                    
                    # Promedios
                    # (wsw - w)_a
                    diff_w_curr = wsw_local - w_curr
                    diff_w_up = wsw_up - w_up
                    wsw_minus_w_a = 0.5 * (diff_w_curr + diff_w_up)
                    
                    # (wsw - w)_b
                    diff_w_left = wsw_left - w_left
                    wsw_minus_w_b = 0.5 * (diff_w_curr + diff_w_left)
                    
                    # Psi_ima_b
                    Psi_ima_b = 0.5 * (Psi_ima_curr + Psi_ima_left)
                    
                    # Psi_Tw_a (normalizado por Gw*cpw?)
                    # La ecuación discreta (28) es compleja.
                    # QUICK_START dice: Tw[i,j] = Tw[i,j-1] + (Ga/Gw) * Meξ * promedio_vertical(ΨTw) / cpw
                    # INSTRUCCIONES dice: ΨTw_punto_a = 0.5 * [ΨTw[i,j]/(cpw[i,j]*Gw[i,j]) + ΨTw[i,j-1]/(cpw[i,j-1]*Gw[i,j-1])]
                    # Y luego: Tw[i,j] = Tw[i,j-1] + Ga * Meξ * ΨTw_punto_a
                    # Vamos a usar la forma de INSTRUCCIONES que parece más rigurosa.
                    
                    Gw_curr = self.malla.Gw[i,j] # Valor actual (iteración anterior o inicial)
                    Gw_up = self.malla.Gw[i,j-1]
                    
                    # Evitar división por cero
                    if abs(Gw_curr) < 1e-10:
                        Gw_curr = 1e-10
                    if abs(Gw_up) < 1e-10:
                        Gw_up = 1e-10
                    
                    term_curr = Psi_Tw_curr / (cpw_local * Gw_curr)
                    term_up = Psi_Tw_up / (cpw_up * Gw_up)
                    Psi_Tw_a_weighted = 0.5 * (term_curr + term_up)
                    
                    # Actualizar variables con SUB-RELAJACIÓN
                    alpha = 0.3  # Factor de sub-relajación (0.3 = 30% nuevo, 70% viejo - más conservador)
                    
                    # 1. Gw
                    Gw_new = disc.calc_Gw_next(Gw_up, Ga, Me_xi, wsw_minus_w_a, 0)
                    self.malla.Gw[i,j] = alpha * Gw_new + (1-alpha) * self.malla.Gw[i,j]
                    
                    # 2. w
                    w_new = disc.calc_w_next(w_left, Me_xi, wsw_minus_w_b, 0)
                    self.malla.w[i,j] = alpha * w_new + (1-alpha) * self.malla.w[i,j]
                    
                    # 3. ima
                    ima_new = disc.calc_ima_next(ima_left, Me_xi, Psi_ima_b)
                    self.malla.ima[i,j] = alpha * ima_new + (1-alpha) * self.malla.ima[i,j]
                    
                    # 4. Tw
                    Tw_new = T_up + Ga * Me_xi * Psi_Tw_a_weighted
                    
                    # Clip para estabilidad
                    Tw_new = np.clip(Tw_new, 270, 350)
                    
                    self.malla.Tw[i,j] = alpha * Tw_new + (1-alpha) * self.malla.Tw[i,j]
            
            # Calcular residuo relativo máximo en Tw
            # Evitar división por cero
            denom = np.abs(Tw_old)
            denom[denom < 1e-10] = 1.0
            residuo = np.max(np.abs(self.malla.Tw - Tw_old) / denom)
            
            if residuo < tol:
                print(f"  GS converged at iter {k}, residuo={residuo:.2e}")
                return True, k
        
        print(f"  GS NOT converged after {max_iter} iters, residuo={residuo:.2e}")        
        return False, max_iter

    def solve_run(self, datos_corrida, Nx=40, Nz=80):
        print("DEBUG: Entrando a solve_run", flush=True)
        """
        Ejecuta la simulación para una corrida experimental.
        """
        # 1. Preprocesar
        print("DEBUG: Preprocesando...", flush=True)
        conds = self._preprocesar(datos_corrida)
        print("DEBUG: Preprocesado listo.", flush=True)
        
        # 2. Inicializar Malla
        print("DEBUG: Inicializando malla...", flush=True)
        self.malla = Malla(Nx, Nz)
        self.malla.set_frontera_agua(conds['Tw_i'], conds['Gw_i'])
        self.malla.set_frontera_aire(conds['w_i'], conds['ima_i'])
        
        # Inicializar campo interior con valores de frontera (guess inicial plano)
        # Agua: temperatura decrece linealmente de Tw_i a Tw_o_target
        Tw_guess = np.linspace(conds['Tw_i'], conds['Tw_o_target'], Nz+2)
        for j in range(Nz+2):
            self.malla.Tw[:, j] = Tw_guess[j]
        
        # Gw: decrece ligeramente por evaporación (guess ~2% pérdida)
        for j in range(Nz+2):
            self.malla.Gw[:, j] = conds['Gw_i'] * (1.0 - 0.02 * j / (Nz+1))
        
        # Aire: humedad y entalpía aumentan linealmente
        # Estimar w_o y ima_o basados en transferencia típica
        w_gain = 0.005  # guess conservador
        ima_gain = 20000  # J/kg guess
        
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
        
        for it_bis in range(30): # Max 30 iteraciones bisección
            Me_xi = 0.5 * (Me_min + Me_max)
            
            # Resolver campo 2D
            converged, it_gs = self._gauss_seidel(Me_xi, conds)
            
            if not converged:
                print(f"Warning: Gauss-Seidel not converged at Me={Me_xi}")
            
            # Calcular Tw salida
            Tw_out = self.malla.get_promedios_salida()
            
            error = Tw_out - target_Tw
            
            print(f"Bisección {it_bis}: Me={Me_xi:.5f}, Tw_out={Tw_out:.2f}, Target={target_Tw:.2f}, Error={error:.4f}")
            
            if abs(error) < 0.05: # Tolerancia 0.05 K (~0.05 C)
                # Calcular Me global
                # Me = Nz * mean(Me_eta) = Nz * mean(Ga/Gw * Me_xi)
                # Gw varía, usar promedio
                Gw_avg = np.mean(self.malla.Gw[2:Nx+2, 2:Nz+2])
                Me_global = Nz * (conds['Ga'] / Gw_avg) * Me_xi
                
                return {
                    'Me_xi': Me_xi,
                    'Me_global': Me_global,
                    'Tw_out': Tw_out,
                    'error': error,
                    'converged': True
                }
            
            if error > 0:
                # Salida muy caliente -> falta enfriamiento -> aumentar Me
                Me_min = Me_xi
            else:
                # Salida muy fría -> mucho enfriamiento -> disminuir Me
                Me_max = Me_xi
                
        return {'converged': False}
