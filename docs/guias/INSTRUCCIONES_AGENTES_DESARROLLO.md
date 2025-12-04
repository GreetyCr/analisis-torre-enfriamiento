# INSTRUCCIONES PARA AGENTES DE DESARROLLO
## Proyecto Final: Torre de Enfriamiento de Flujo Cruzado

---

## 🎯 OBJETIVO PRINCIPAL

Desarrollar un código en Python que implemente el **modelo de Poppe** para torres de enfriamiento de flujo cruzado, con el fin de:

1. **ETAPA 1 - CALIBRACIÓN**: Estimar el coeficiente volumétrico de transferencia de masa (hd·afi) para 4 corridas experimentales
2. **ETAPA 2 - CORRELACIÓN**: Generar una correlación adimensional Sh = C·Re^m·Sc^n
3. **ETAPA 3 - DIMENSIONAMIENTO**: Diseñar una torre para enfriar 160 L/s de agua desde 40°C hasta 28°C

---

## 📊 DATOS DE ENTRADA (Cuadro 1 del enunciado)

### Geometría de la Torre de Laboratorio:
```python
# Dimensiones del empaque
Lx = 0.78  # m - ancho (dirección flujo de aire)
Lz = 0.80  # m - altura (dirección flujo de agua)
Ly = 0.70  # m - profundidad (invariante)

# Áreas calculadas
Aa = Lz * Ly  # 0.56 m² - área frontal aire
Aw = Lx * Ly  # 0.546 m² - área proyectada agua
Vfi = Lx * Ly * Lz  # 0.4368 m³ - volumen empaque
```

### Propiedades del Relleno:
```python
afi = 200  # m²/m³ - área interfacial específica
epsilon = 0.95  # porosidad (adimensional)
Dh = 4 * epsilon / afi  # 0.019 m - diámetro hidráulico
```

### Condiciones de Operación:
```python
V_dot_a = 3.4  # m³/s - caudal volumétrico de aire (CONSTANTE)
ua = V_dot_a / Aa  # 6.07 m/s - velocidad superficial aire
Twb = 20.5  # °C - temperatura bulbo húmedo (Valle Central CR)
patm = 101325  # Pa - presión atmosférica
```

### Datos Experimentales (4 Corridas):
```python
# Corrida | Tw,i | Tw,o | Ta,i | Ta,o | φi   | φo    | V_dot_w (m³/s)
# --------|------|------|------|------|------|-------|----------------
#    1    | 45.0 | 27.0 | 24.3 | 25.6 | 71.8 | 84.67 | 2.640×10⁻⁴
#    2    | 40.0 | 27.5 | 24.7 | 25.3 | 76.6 | 86.20 | 4.215×10⁻⁴
#    3    | 40.0 | 27.5 | 24.4 | 25.3 | 76.4 | 87.77 | 5.396×10⁻⁴
#    4    | 40.0 | 28.0 | 24.1 | 27.6 | 73.2 | 92.33 | 7.562×10⁻⁴

corridas = {
    1: {'Tw_i': 45.0, 'Tw_o': 27.0, 'Ta_i': 24.3, 'Ta_o': 25.6, 
        'phi_i': 71.8, 'phi_o': 84.67, 'V_dot_w': 2.640e-4},
    2: {'Tw_i': 40.0, 'Tw_o': 27.5, 'Ta_i': 24.7, 'Ta_o': 25.3, 
        'phi_i': 76.6, 'phi_o': 86.20, 'V_dot_w': 4.215e-4},
    3: {'Tw_i': 40.0, 'Tw_o': 27.5, 'Ta_i': 24.4, 'Ta_o': 25.3, 
        'phi_i': 76.4, 'phi_o': 87.77, 'V_dot_w': 5.396e-4},
    4: {'Tw_i': 40.0, 'Tw_o': 28.0, 'Ta_i': 24.1, 'Ta_o': 27.6, 
        'phi_i': 73.2, 'phi_o': 92.33, 'V_dot_w': 7.562e-4}
}
```

---

## 🔬 ECUACIONES GOBERNANTES (Modelo de Poppe)

### Sistema de 4 EDPs Acopladas en Coordenadas Adimensionales:

**Variables:**
- ξ = x/Lx (coordenada horizontal adimensional)
- η = z/Lz (coordenada vertical adimensional)
- Gw(ξ,η) = velocidad másica del agua [kg/m²·s]
- w(ξ,η) = humedad específica del aire [kg_vapor/kg_aire_seco]
- ima(ξ,η) = entalpía del aire húmedo [J/kg_aire_seco]
- Tw(ξ,η) = temperatura del agua [K]

#### **Ecuación 1 - Balance de Masa del Agua:**
```
∂Gw/∂η = -Ga · Meξ · (wsw - w)|a
```

#### **Ecuación 2 - Balance de Humedad del Aire:**
```
∂w/∂ξ = Meξ · (wsw - w)|b
```

#### **Ecuación 3 - Balance de Entalpía del Aire:**
```
∂ima/∂ξ = Meξ · Ψima|b

donde:
Ψima = (ima,sw - ima) + (Lef - 1)·[ima,sw - ima - iv·(wsw - w)]
```

#### **Ecuación 4 - Balance de Energía del Agua:**
```
∂Tw/∂η = (Ga/Gw) · Meξ · ΨTw|a / cpw

donde:
ΨTw = (wsw - w)·cpw·Tw - (ima,sw - ima) - (Lef - 1)·[ima,sw - ima - (wsw - w)·iv]
```

### Número de Merkel Local:
```python
Meξ = (hd * afi * Lx * Δξ) / Ga = (hd * afi * Lz * Δη) / Ga
```
**IMPORTANTE**: Meξ es la INCÓGNITA a ajustar en cada corrida

---

## 🧮 DISCRETIZACIÓN (Diferencias Finitas Backward)

### Malla Computacional:
```python
Nx = 40  # celdas en dirección x (aire)
Nz = 80  # celdas en dirección z (agua)
Δξ = 1.0 / Nx  # paso adimensional horizontal
Δη = 1.0 / Nz  # paso adimensional vertical

# Índices: i = 1...Nx+1 (horizontal), j = 1...Nz+1 (vertical)
```

### Ecuaciones Discretizadas:

#### **Ecuación Discreta 1:**
```python
Gw[i,j] = Gw[i,j-1] - Ga * Meξ * (wsw - w)_punto_a

donde:
(wsw - w)_punto_a = 0.5 * [(wsw[i,j] - w[i,j]) + (wsw[i,j-1] - w[i,j-1])]
```

#### **Ecuación Discreta 2:**
```python
w[i,j] = w[i-1,j] + Meξ * (wsw - w)_punto_b

donde:
(wsw - w)_punto_b = 0.5 * [(wsw[i,j] - w[i,j]) + (wsw[i-1,j] - w[i-1,j])]
```

#### **Ecuación Discreta 3:**
```python
ima[i,j] = ima[i-1,j] + Meξ * Ψima_punto_b

donde:
Ψima[i,j] = (ima_sw[i,j] - ima[i,j]) + (Lef[i,j] - 1) * [ima_sw[i,j] - ima[i,j] - iv[i,j]*(wsw[i,j] - w[i,j])]
Ψima_punto_b = 0.5 * [Ψima[i,j] + Ψima[i-1,j]]
```

#### **Ecuación Discreta 4:**
```python
Tw[i,j] = Tw[i,j-1] + (Ga/cpw) * Meξ * ΨTw_punto_a

donde:
ΨTw[i,j] = (wsw[i,j] - w[i,j])*cpw[i,j]*Tw[i,j] - (ima_sw[i,j] - ima[i,j]) 
           - (Lef[i,j] - 1)*[ima_sw[i,j] - ima[i,j] - (wsw[i,j] - w[i,j])*iv[i,j]]

ΨTw_punto_a = 0.5 * [ΨTw[i,j]/(cpw[i,j]*Gw[i,j]) + ΨTw[i,j-1]/(cpw[i,j-1]*Gw[i,j-1])]
```

---

## 🔧 PROPIEDADES TERMOFÍSICAS (Apéndice B de Kloppers & Kröger)

### CRÍTICO: Todas las temperaturas en KELVIN

#### **1. Calor específico del aire seco:**
```python
def cpa(T):
    """T en Kelvin"""
    return (1.045356e3 - 3.161783e-1*T 
            + 7.083814e-4*T**2 - 2.705209e-7*T**3)  # J/(kg·K)
```

#### **2. Presión de vapor saturado:**
```python
def pv_saturado(T):
    """T en Kelvin"""
    z = (10.79586 * (1 - 273.16/T) 
         + 5.02808 * np.log10(273.16/T)
         + 1.50474e-4 * (1 - 10**(8.29692*(T/273.16 - 1)))
         + 4.2873e-4 * (10**(4.76955*(1 - 273.16/T)) - 1)
         + 2.786118312)
    return 10**z  # Pa
```

#### **3. Calor específico del vapor:**
```python
def cpv(T):
    """T en Kelvin"""
    return (1.3605e3 + 2.31334*T - 2.46784e-10*T**5 
            + 5.91332e-13*T**6)  # J/(kg·K)
```

#### **4. Calor específico del agua:**
```python
def cpw(T):
    """T en Kelvin"""
    return (8.15599e3 - 2.80627e1*T + 5.11283e-2*T**2 
            - 2.17582e-13*T**6)  # J/(kg·K)
```

#### **5. Calor latente de vaporización:**
```python
def ifg(T):
    """T en Kelvin"""
    return (3.4831814e6 - 5.8627703e3*T + 12.139568*T**2 
            - 1.40290431e-2*T**3)  # J/kg

ifg0 = ifg(273.15)  # = 2,501,600 J/kg
```

#### **6. Humedad específica de saturación:**
```python
def wsw(Tw, patm):
    """Tw en Kelvin, patm en Pa"""
    pv = pv_saturado(Tw)
    return 0.622 * pv / (patm - pv)  # kg_vapor/kg_aire_seco
```

#### **7. Entalpía del aire saturado:**
```python
def ima_saturado(Tw, patm):
    """Tw en Kelvin"""
    wsw_val = wsw(Tw, patm)
    return cpa(Tw)*Tw + wsw_val*(ifg0 + cpv(Tw)*Tw)  # J/kg_aire_seco
```

#### **8. Entalpía del vapor:**
```python
def iv(Tw):
    """Tw en Kelvin"""
    return ifg0 + cpv(Tw)*Tw  # J/kg
```

#### **9. Entalpía del aire húmedo:**
```python
def ima(Ta, w):
    """Ta en Kelvin, w adimensional"""
    return cpa(Ta)*Ta + w*(ifg0 + cpv(Ta)*Ta)  # J/kg_aire_seco
```

#### **10. Factor de Lewis (Bosnjakovic):**
```python
def Lewis_factor(wsw, w):
    """Para aire NO saturado"""
    if w >= wsw:  # aire saturado o supersaturado
        return 1.0  # o usar fórmula modificada
    ratio = (wsw + 0.622) / (w + 0.622)
    return 0.865**0.667 * (ratio - 1) / np.log(ratio)
```

#### **11. Densidad del aire seco:**
```python
def rho_da(Ta, phi, patm):
    """Ta en Kelvin, phi en %, patm en Pa"""
    pv = phi/100 * pv_saturado(Ta)
    pd = patm - pv  # presión parcial aire seco
    Rda = 287.055  # J/(kg·K) - constante específica aire seco
    return pd / (Rda * Ta)  # kg/m³
```

---

## 🔄 ALGORITMO DE SOLUCIÓN (Doble Bucle Iterativo)

### Estructura General:
```
PARA cada corrida experimental (k = 1, 2, 3, 4):
    
    PASO 1: PREPROCESAMIENTO
    - Calcular condiciones iniciales de entrada
    - Inicializar campos 2D con condiciones de frontera
    
    PASO 2: BUCLE EXTERNO (Ajuste de Meξ por bisección)
    ┌───────────────────────────────────────────┐
    │ OBJETIVO: Encontrar Meξ tal que          │
    │ Tw_salida_calculado = Tw_salida_medido    │
    └───────────────────────────────────────────┘
    
    Meξ_min = 0.001
    Meξ_max = 2.0
    tolerancia_T = 1e-4  # K
    
    MIENTRAS |Tw_o_calc - Tw_o_exp| > tolerancia_T:
        
        Meξ = (Meξ_min + Meξ_max) / 2
        
        PASO 3: BUCLE INTERNO (Gauss-Seidel 2D)
        ┌───────────────────────────────────────────┐
        │ OBJETIVO: Resolver el sistema discreto    │
        │ hasta convergencia del campo 2D           │
        └───────────────────────────────────────────┘
        
        iteracion = 0
        R_max = 1.0  # residuo inicial
        
        MIENTRAS R_max > 1e-6 Y iteracion < 5000:
            
            PARA j = 2 hasta Nz+1:  # verticalmente (agua)
                PARA i = 2 hasta Nx+1:  # horizontalmente (aire)
                    
                    # Calcular propiedades locales
                    wsw[i,j] = wsw(Tw[i,j], patm)
                    ima_sw[i,j] = ima_saturado(Tw[i,j], patm)
                    iv[i,j] = iv(Tw[i,j])
                    Lef[i,j] = Lewis_factor(wsw[i,j], w[i,j])
                    cpw_local = cpw(Tw[i,j])
                    
                    # Actualizar variables usando ecuaciones discretas
                    Gw[i,j] = ... (Ecuación Discreta 1)
                    w[i,j] = ... (Ecuación Discreta 2)
                    ima[i,j] = ... (Ecuación Discreta 3)
                    Tw[i,j] = ... (Ecuación Discreta 4)
                
                FIN PARA i
            FIN PARA j
            
            # Calcular residuo máximo
            R_max = max(|campo_nuevo - campo_viejo| / |campo_viejo|)
            iteracion += 1
        
        FIN MIENTRAS (convergencia Gauss-Seidel)
        
        # Calcular temperatura de salida promedio
        Tw_o_calc = mean(Tw[1:Nx+1, Nz+1])
        
        # Actualizar límites de bisección
        SI Tw_o_calc > Tw_o_exp:
            Meξ_min = Meξ
        SINO:
            Meξ_max = Meξ
    
    FIN MIENTRAS (convergencia bisección)
    
    PASO 4: CALCULAR NÚMERO DE MERKEL GLOBAL
    Me = nη · Meη_promedio
    
    GUARDAR: Meξ_converged, Me, campos_2D
    
FIN PARA cada corrida
```

---

## 📐 CONDICIONES DE FRONTERA

```python
# Frontera INFERIOR (j=1): Entrada de AGUA
for i in range(1, Nx+2):
    Tw[i, 1] = Tw_i + 273.15  # Convertir a Kelvin
    Gw[i, 1] = Gw_i  # calculado en preprocesamiento

# Frontera IZQUIERDA (i=1): Entrada de AIRE
for j in range(1, Nz+2):
    w[1, j] = w_i  # calculado en preprocesamiento
    ima[1, j] = ima_i  # calculado en preprocesamiento
```

---

## 🎓 PREPROCESAMIENTO (Para cada corrida)

```python
def preprocesar_corrida(datos_corrida, geometria):
    """
    Entrada: diccionario con Tw_i, Tw_o, Ta_i, phi_i, V_dot_w
    Salida: diccionario con todas las condiciones iniciales
    """
    # Convertir temperaturas a Kelvin
    Ta_i_K = datos_corrida['Ta_i'] + 273.15
    Tw_i_K = datos_corrida['Tw_i'] + 273.15
    
    # Calcular humedad de entrada del aire
    pv_i = (datos_corrida['phi_i']/100) * pv_saturado(Ta_i_K)
    w_i = 0.622 * pv_i / (patm - pv_i)
    
    # Calcular entalpía de entrada del aire
    ima_i = cpa(Ta_i_K)*Ta_i_K + w_i*(ifg0 + cpv(Ta_i_K)*Ta_i_K)
    
    # Calcular densidad del aire seco
    rho_da = (patm - pv_i) / (287.055 * Ta_i_K)
    
    # Calcular velocidades másicas
    Ga = rho_da * (V_dot_a / Aa)  # kg/(m²·s) - CONSTANTE en todo el dominio
    
    m_dot_w = 998.0 * datos_corrida['V_dot_w']  # kg/s (ρw ≈ 998 kg/m³)
    Gw_i = m_dot_w / Aw  # kg/(m²·s)
    
    return {
        'w_i': w_i,
        'ima_i': ima_i,
        'Ga': Ga,
        'Gw_i': Gw_i,
        'Tw_i_K': Tw_i_K,
        'Tw_o_exp': datos_corrida['Tw_o'] + 273.15
    }
```

---

## 🔢 NÚMERO DE MERKEL GLOBAL

Después de converger el campo 2D para una corrida:

```python
def calcular_Merkel_global(Gw_field, Ga, Meξ, Nx, Nz):
    """
    Calcula Me global integrando sobre el dominio
    """
    # Calcular Meη en cada celda
    Meη = np.zeros((Nx, Nz))
    for i in range(Nx):
        for j in range(Nz):
            # Promedio de Gw en las 4 esquinas de la celda
            Gw_avg = 0.25 * (Gw[i,j] + Gw[i+1,j] + Gw[i,j+1] + Gw[i+1,j+1])
            Meη[i,j] = (Ga / Gw_avg) * Meξ
    
    # Promedio sobre todas las celdas
    Meη_mean = np.mean(Meη)
    
    # Número de Merkel global
    Me = Nz * Meη_mean
    
    return Me
```

---

## 🧪 ETAPA 2: CORRELACIÓN ADIMENSIONAL

Una vez obtenidos los 4 valores de Me (uno por corrida):

### Paso 1: Extraer hd·afi
```python
for corrida in [1, 2, 3, 4]:
    hd_afi[corrida] = (Me[corrida] * Gw_i[corrida]) / Lz
```

### Paso 2: Calcular números adimensionales
```python
# Para cada corrida calcular:
# 1. Número de Sherwood
Sh = (hd * Dh) / D_AB

# donde D_AB es el coeficiente de difusión vapor-aire
# D_AB ≈ 2.5e-5 m²/s @ 25°C (ajustar por temperatura si es necesario)

# 2. Número de Reynolds
Re = (rho_aire * ua * Dh) / mu_aire

# donde mu_aire ≈ 1.8e-5 Pa·s @ 25°C

# 3. Número de Schmidt
Sc = mu_aire / (rho_aire * D_AB)
```

### Paso 3: Regresión lineal múltiple
```python
import numpy as np
from sklearn.linear_model import LinearRegression

# Preparar datos
X = np.log([[Re1, Sc1],
            [Re2, Sc2],
            [Re3, Sc3],
            [Re4, Sc4]])

y = np.log([Sh1, Sh2, Sh3, Sh4])

# Ajustar modelo: ln(Sh) = ln(C) + m·ln(Re) + n·ln(Sc)
modelo = LinearRegression()
modelo.fit(X, y)

# Extraer coeficientes
ln_C = modelo.intercept_
m = modelo.coef_[0]
n = modelo.coef_[1]
C = np.exp(ln_C)

print(f"Correlación: Sh = {C:.4f} * Re^{m:.4f} * Sc^{n:.4f}")
print(f"R² = {modelo.score(X, y):.4f}")
```

---

## 🏗️ ETAPA 3: DIMENSIONAMIENTO (160 L/s)

### Datos de Diseño:
```python
# IMPORTANTE: Revisar estas temperaturas con el enunciado
# El enunciado dice: "desde 28°C (salida) hasta 40°C (entrada)"
# Pero típicamente el agua CALIENTE entra y FRÍA sale
# Verificar cuál es la convención correcta

V_dot_w_diseño = 0.160  # m³/s = 160 L/s
Tw_entrada_diseño = 40.0 + 273.15  # K (agua caliente entra)
Tw_salida_diseño = 28.0 + 273.15  # K (agua fría sale)

# Condiciones ambientales Valle Central
Ta_diseño = 24.0 + 273.15  # K (temperatura ambiente típica)
phi_diseño = 75.0  # % (humedad relativa típica)
Twb_diseño = 20.5 + 273.15  # K (bulbo húmedo)
```

### Estrategia de Diseño:

**OPCIÓN A: Escalar torre de laboratorio**
```python
# Mantener geometría proporcional Lx/Lz = 0.78/0.80 ≈ 1
# Escalar hasta alcanzar el caudal y ΔT deseado

# Factor de escala inicial
factor_escala = sqrt(V_dot_w_diseño / V_dot_w_lab)

# Dimensiones candidatas
Lx_diseño = factor_escala * 0.78  # m
Lz_diseño = factor_escala * 0.80  # m
Ly_diseño = factor_escala * 0.70  # m (o fijo = 1.0 m por restricciones constructivas)
```

**OPCIÓN B: Tren de torres en paralelo**
```python
# Si una sola torre resulta muy grande:
n_torres = ceil(V_dot_w_diseño / V_dot_w_max_por_torre)
V_dot_w_por_torre = V_dot_w_diseño / n_torres
```

### Procedimiento de Dimensionamiento:
```
1. Proponer dimensiones iniciales (Lx, Lz, Ly)

2. Calcular hd·afi usando la correlación:
   Sh = C * Re^m * Sc^n
   → hd = (Sh * D_AB) / Dh
   → usar valor de afi = 200 m²/m³

3. Resolver el sistema discretizado con:
   - Entrada: Tw_entrada_diseño, Ta_diseño, phi_diseño
   - Incógnita: Meξ
   - Objetivo: que Tw_salida_calc = Tw_salida_diseño

4. Verificar que:
   - Dimensiones sean razonables (no >10 m)
   - Velocidades sean factibles (ua entre 2-8 m/s)
   - No haya supersaturación problemática del aire

5. Iterar sobre dimensiones hasta cumplir especificaciones
```

---

## 📊 VERIFICACIONES Y DIAGNÓSTICOS

### Chequeos Dimensionales:
```python
# Verificar que las unidades sean consistentes
assert Meξ.is_dimensionless
assert Gw.units == 'kg/(m²·s)'
assert w.is_dimensionless  # kg/kg
assert ima.units == 'J/kg'
assert Tw.units == 'K'
```

### Verificaciones Físicas:
```python
# 1. Temperatura del agua debe DISMINUIR verticalmente
assert all(Tw[:, j] >= Tw[:, j+1] for j in range(1, Nz+1))

# 2. Humedad del aire debe AUMENTAR horizontalmente
assert all(w[i, :] >= w[i-1, :] for i in range(2, Nx+2))

# 3. Velocidad másica del agua debe DISMINUIR (evaporación)
assert all(Gw[:, j] >= Gw[:, j+1] for j in range(1, Nz+1))

# 4. Temperaturas en rango físico
assert all(270 < Tw < 350)  # entre -3°C y 77°C
assert all(270 < Ta < 350)
```

---

## 🎨 VISUALIZACIONES REQUERIDAS

```python
import matplotlib.pyplot as plt
import numpy as np

# 1. Campos de temperatura 2D (contornos)
plt.contourf(Tw - 273.15, levels=20, cmap='hot')
plt.colorbar(label='Tw [°C]')
plt.xlabel('Dirección aire (ξ)')
plt.ylabel('Dirección agua (η)')

# 2. Perfiles verticales de temperatura
for i in [1, Nx//4, Nx//2, 3*Nx//4, Nx]:
    plt.plot(Tw[i, :] - 273.15, label=f'ξ={i*Δξ:.2f}')

# 3. Perfiles horizontales de humedad
for j in [1, Nz//4, Nz//2, 3*Nz//4, Nz]:
    plt.plot(w[:, j] * 1000, label=f'η={j*Δη:.2f}')  # g/kg

# 4. Factor de Lewis en el dominio
plt.contourf(Lef, levels=20)

# 5. Región de supersaturación (si existe)
supersaturated = (w >= wsw)
plt.contourf(supersaturated.astype(int), levels=[0, 0.5, 1])
```

---

## 🚨 PUNTOS CRÍTICOS DE ATENCIÓN

### 1. **Conversión de Unidades**
- SIEMPRE trabajar en Kelvin internamente
- Convertir °C → K al leer datos
- Convertir K → °C solo para reportar resultados

### 2. **Números de Merkel**
- `Meξ` es LOCAL (por paso de malla) - Es la INCÓGNITA a ajustar
- `Me` es GLOBAL (por torre completa) - Se calcula después de converger
- NO confundir ambos conceptos

### 3. **Promedios en Puntos Medios**
- Las ecuaciones discretas requieren promedios en "punto a" (vertical) y "punto b" (horizontal)
- No omitir estos promedios o la solución será incorrecta

### 4. **Supersaturación**
- Si `w > wsw` en alguna celda, el aire está supersaturado
- Usar ecuaciones modificadas (ver Sección 3 del artículo)
- Considerar condensación como niebla

### 5. **Convergencia del Bucle Interno**
- Criterio: residuo relativo < 1e-6
- Si no converge en 5000 iteraciones, reducir Meξ o refinar malla

### 6. **Convergencia del Bucle Externo**
- Criterio: |Tw_o_calc - Tw_o_exp| < 1e-4 K
- Bisección debe converger en ~20 iteraciones

---

## 📦 ESTRUCTURA DEL CÓDIGO SUGERIDA

```
proyecto_torre/
│
├── main.py                    # Script principal
├── propiedades.py             # Funciones termofísicas (Apéndice B)
├── discretizacion.py          # Ecuaciones discretas
├── solver.py                  # Algoritmo Gauss-Seidel + Bisección
├── correlacion.py             # Regresión Sh vs Re, Sc
├── dimensionamiento.py        # Diseño torre de 160 L/s
├── visualizacion.py           # Gráficos y reportes
├── validacion.py              # Chequeos dimensionales y físicos
│
├── datos/
│   └── corridas_experimentales.json
│
├── resultados/
│   ├── corrida_1/
│   ├── corrida_2/
│   ├── corrida_3/
│   └── corrida_4/
│
└── figuras/
    ├── campos_temperatura.png
    ├── perfiles_humedad.png
    └── correlacion_Sh.png
```

---

## 🧪 TEST CASES PARA VALIDACIÓN

### Test 1: Propiedades Termodinámicas
```python
# Verificar valores conocidos
T_test = 298.15  # 25°C
assert abs(cpa(T_test) - 1005.7) < 1  # J/(kg·K)
assert abs(pv_saturado(T_test) - 3169) < 10  # Pa
```

### Test 2: Balance de Masa
```python
# El agua evaporada debe salir por el aire
evaporado = Gw[i, 1] - Gw[i, Nz+1]  # kg/(m²·s)
ganancia_aire = Ga * (w[Nx+1, j] - w[1, j])  # kg/(m²·s)
assert abs(evaporado - ganancia_aire) / evaporado < 0.01  # error < 1%
```

### Test 3: Balance de Energía
```python
# Calor cedido por agua = Calor ganado por aire
Q_agua = m_dot_w * cpw_avg * (Tw_i - Tw_o)
Q_aire = m_dot_a * (ima_o - ima_i)
assert abs(Q_agua - Q_aire) / Q_agua < 0.05  # error < 5%
```

---

## 📚 REFERENCIAS DEL ARTÍCULO DE KLOPPERS & KRÖGER

### Secciones ESENCIALES para implementación:
- **Sección 2**: Ecuaciones gobernantes (aire no saturado)
- **Sección 3**: Ecuaciones para aire supersaturado
- **Sección 4**: Procedimiento de solución numérica
- **Figuras 2-5**: Discretización del dominio 2D
- **Apéndice A**: Expresión de ΔT como función de Δi
- **Apéndice B**: Propiedades termofísicas (CRÍTICO)

### Ecuaciones clave del artículo:
- Eq. (2): Balance de masa del agua → ∂Gw/∂z
- Eq. (8): Balance de humedad → ∂w/∂x
- Eq. (15): Balance de entalpía aire → ∂ima/∂x
- Eq. (16): Balance de energía agua → ∂Tw/∂z
- Eq. (25-28): Versiones discretizadas
- Eq. (B.1-B.7): Propiedades termofísicas

---

## ✅ CRITERIOS DE ÉXITO

1. **Convergencia numérica**: Gauss-Seidel converge en <1000 iteraciones
2. **Reproducción experimental**: |Tw_o_calc - Tw_o_exp| < 0.1°C para las 4 corridas
3. **Calidad de correlación**: R² > 0.95 en regresión Sh vs (Re, Sc)
4. **Diseño factible**: Torre de 160 L/s con dimensiones razonables (<10 m)
5. **Conservación de masa y energía**: Errores < 5%
6. **Código funcional**: Sin errores, bien documentado, modular

---

## 🎯 ROADMAP DE DESARROLLO

### Fase 1: Infraestructura (2-3 días)
- [ ] Implementar funciones de propiedades termofísicas
- [ ] Crear estructura de datos para malla 2D
- [ ] Escribir módulo de validación dimensional

### Fase 2: Solver Básico (3-4 días)
- [ ] Implementar ecuaciones discretas
- [ ] Codificar Gauss-Seidel 2D
- [ ] Agregar bucle de bisección para Meξ
- [ ] Testear con Corrida 1

### Fase 3: Calibración (2-3 días)
- [ ] Procesar las 4 corridas experimentales
- [ ] Extraer números de Merkel
- [ ] Validar resultados vs. datos medidos

### Fase 4: Correlación (1-2 días)
- [ ] Calcular números adimensionales
- [ ] Regresión lineal múltiple
- [ ] Análisis de residuos

### Fase 5: Dimensionamiento (2-3 días)
- [ ] Implementar solver de diseño
- [ ] Iterar sobre geometrías candidatas
- [ ] Seleccionar configuración óptima

### Fase 6: Visualización y Reporte (2-3 días)
- [ ] Generar gráficos de campos 2D
- [ ] Análisis de sensibilidad climática
- [ ] Redactar conclusiones

**TIEMPO TOTAL ESTIMADO: 12-18 días**

---

## 🔗 DEPENDENCIAS DE PYTHON

```python
# requirements.txt
numpy>=1.21.0
scipy>=1.7.0
matplotlib>=3.4.0
pandas>=1.3.0
scikit-learn>=0.24.0
```

---

## 📞 CONTACTO Y SOPORTE

Para dudas sobre:
- **Modelo físico**: Revisar artículo de Kloppers & Kröger (2004)
- **Implementación numérica**: Consultar metodología_PF.docx
- **Datos experimentales**: Ver Cuadro 1 en PF.pdf

---

**Última actualización**: 02/12/2024  
**Versión del documento**: 1.0  
**Estado**: LISTO PARA IMPLEMENTACIÓN
