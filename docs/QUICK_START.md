# 🚀 QUICK START: Implementación Torre de Enfriamiento
## Resumen Ejecutivo para Agentes de Desarrollo

---

## 📋 TL;DR - ¿Qué hay que hacer?

**ETAPA 1**: Calibrar modelo con 4 corridas experimentales → Obtener 4 números de Merkel  
**ETAPA 2**: Ajustar correlación Sh = C·Re^m·Sc^n  
**ETAPA 3**: Dimensionar torre para 160 L/s (40°C → 28°C)

---

## 🎯 Las 4 Ecuaciones que Tienes que Resolver

```python
# En cada nodo (i,j) de la malla 2D:

# 1. Velocidad másica del agua (vertical)
Gw[i,j] = Gw[i,j-1] - Ga * Meξ * promedio_vertical(wsw - w)

# 2. Humedad del aire (horizontal)
w[i,j] = w[i-1,j] + Meξ * promedio_horizontal(wsw - w)

# 3. Entalpía del aire (horizontal)
ima[i,j] = ima[i-1,j] + Meξ * promedio_horizontal(Ψima)

# 4. Temperatura del agua (vertical)
Tw[i,j] = Tw[i,j-1] + (Ga/Gw) * Meξ * promedio_vertical(ΨTw) / cpw
```

**Incógnita**: `Meξ` (ajustar hasta que Tw_salida_calculado = Tw_salida_experimental)

---

## 📊 Datos de Entrada (Copiar y Pegar)

```python
# Geometría torre laboratorio
Lx, Lz, Ly = 0.78, 0.80, 0.70  # m
afi = 200  # m²/m³
epsilon = 0.95
Dh = 4 * epsilon / afi  # 0.019 m

# Operación
V_dot_a = 3.4  # m³/s (CONSTANTE)
patm = 101325  # Pa
Twb = 20.5  # °C

# 4 Corridas experimentales (Tw_i, Tw_o, Ta_i, phi_i, V_dot_w)
corridas = {
    1: (45.0, 27.0, 24.3, 71.8, 2.640e-4),
    2: (40.0, 27.5, 24.7, 76.6, 4.215e-4),
    3: (40.0, 27.5, 24.4, 76.4, 5.396e-4),
    4: (40.0, 28.0, 24.1, 73.2, 7.562e-4)
}

# Malla
Nx, Nz = 40, 80
```

---

## 🔬 Propiedades Termofísicas (Apéndice B - Kloppers)

**CRÍTICO**: Todas las T en **KELVIN**

```python
def cpa(T):  # J/(kg·K)
    return 1.045356e3 - 3.161783e-1*T + 7.083814e-4*T**2 - 2.705209e-7*T**3

def pv_sat(T):  # Pa
    z = (10.79586*(1 - 273.16/T) + 5.02808*np.log10(273.16/T)
         + 1.50474e-4*(1 - 10**(8.29692*(T/273.16 - 1)))
         + 4.2873e-4*(10**(4.76955*(1 - 273.16/T)) - 1)
         + 2.786118312)
    return 10**z

def cpv(T):  # J/(kg·K)
    return 1.3605e3 + 2.31334*T - 2.46784e-10*T**5 + 5.91332e-13*T**6

def cpw(T):  # J/(kg·K)
    return 8.15599e3 - 2.80627e1*T + 5.11283e-2*T**2 - 2.17582e-13*T**6

def ifg(T):  # J/kg
    return 3.4831814e6 - 5.8627703e3*T + 12.139568*T**2 - 1.40290431e-2*T**3

ifg0 = 2501600  # J/kg @ 0°C

def wsw(Tw, patm):  # kg/kg
    pv = pv_sat(Tw)
    return 0.622 * pv / (patm - pv)

def ima_sat(Tw):  # J/kg
    w = wsw(Tw, patm)
    return cpa(Tw)*Tw + w*(ifg0 + cpv(Tw)*Tw)

def Lewis_factor(wsw, w):
    ratio = (wsw + 0.622) / (w + 0.622)
    return 0.865**0.667 * (ratio - 1) / np.log(ratio)
```

---

## 🔄 Algoritmo (3 Bucles Anidados)

```python
for corrida in [1, 2, 3, 4]:
    
    # PREPROCESAMIENTO
    w_i = calcular_humedad_entrada(Ta_i, phi_i)
    ima_i = calcular_entalpia_entrada(Ta_i, w_i)
    Ga = calcular_velocidad_masica_aire(Ta_i, phi_i)
    Gw_i = calcular_velocidad_masica_agua(V_dot_w)
    
    # BISECCIÓN (Bucle 1: Ajustar Meξ)
    Meξ_min, Meξ_max = 0.001, 2.0
    while |Tw_salida_calc - Tw_salida_exp| > 1e-4:
        Meξ = (Meξ_min + Meξ_max) / 2
        
        # GAUSS-SEIDEL (Bucle 2: Converger campo 2D)
        iteracion = 0
        while residuo > 1e-6 and iteracion < 5000:
            
            # BARRIDO 2D (Bucle 3: Actualizar cada nodo)
            for j in range(2, Nz+2):
                for i in range(2, Nx+2):
                    # Calcular propiedades locales
                    wsw_local = wsw(Tw[i,j])
                    ima_sw = ima_sat(Tw[i,j])
                    Lef = Lewis_factor(wsw_local, w[i,j])
                    
                    # Resolver 4 ecuaciones
                    Gw[i,j] = ...
                    w[i,j] = ...
                    ima[i,j] = ...
                    Tw[i,j] = ...
            
            residuo = calcular_residuo_maximo()
            iteracion += 1
        
        Tw_salida_calc = np.mean(Tw[:, -1])
        actualizar_limites_biseccion()
    
    # POST-PROCESAMIENTO
    Me_global = calcular_Merkel_global(Gw, Ga, Meξ)
    guardar_resultados(corrida, Me_global, campos_2D)
```

---

## 🎓 Orden de Implementación

```
DÍA 1: Infraestructura
├─ propiedades.py → Funciones del Apéndice B
├─ test_propiedades.py → Validar con valores conocidos
└─ malla.py → Crear arrays 2D con condiciones de frontera

DÍA 2: Solver Básico
├─ ecuaciones_discretas.py → Implementar Ec. (1-4)
├─ gauss_seidel.py → Bucle interno
└─ test_corrida_1.py → Primera simulación

DÍA 3: Calibración
├─ biseccion.py → Bucle externo
├─ procesar_corridas.py → Las 4 corridas
└─ extraer_Merkel.py → Obtener Me[1..4]

DÍA 4: Correlación
├─ calcular_adimensionales.py → Sh, Re, Sc
├─ regresion.py → Ajustar C, m, n
└─ visualizar_correlacion.py

DÍA 5: Dimensionamiento
├─ diseño_torre.py → 160 L/s
└─ optimizar_geometria.py → Iterar dimensiones
```

---

## ⚠️ Top 5 Errores a Evitar

1. **❌ Olvidar convertir °C → K**: `T_kelvin = T_celsius + 273.15`
2. **❌ Confundir Meξ (local) con Me (global)**: Meξ es por celda, Me es por torre completa
3. **❌ No promediar en puntos medios**: `(wsw - w)|a = 0.5·[(i,j) + (i,j-1)]`
4. **❌ Índices fuera de rango**: `i ∈ [1, Nx+1]`, `j ∈ [1, Nz+1]`
5. **❌ No verificar convergencia**: Siempre chequear que residuo < 1e-6

---

## 📚 Documentación Completa

- **`INSTRUCCIONES_AGENTES_DESARROLLO.md`** → Guía completa (40 páginas)
- **`GUIA_CONTEXTO_LIBRO_KLOPPERS.md`** → Qué leer del artículo (10 páginas)
- **Este archivo** → Quick start (2 páginas)

---

## 🔗 Referencias Esenciales del Artículo

| Necesito... | Ir a... |
|-------------|---------|
| Ecuaciones gobernantes | Sección 2, Ec. (2,8,15,16) |
| Ecuaciones discretas | Sección 4, Ec. (25-28) |
| Propiedades termofísicas | Apéndice B (copiar código) |
| Factor de Lewis | Después de Ec. (14) |
| Número de Merkel | Ec. (34) y (38) |
| Ejemplo de validación | Sección 6 |

---

## ✅ Checklist Pre-Codificación

- [ ] Entiendo que x = horizontal (aire), z = vertical (agua)
- [ ] Sé que Meξ es la incógnita a ajustar por bisección
- [ ] Tengo claras las 4 ecuaciones discretas
- [ ] Copié correctamente las funciones del Apéndice B
- [ ] Verifiqué que TODAS las temperaturas están en Kelvin
- [ ] Entiendo qué son los promedios en puntos a y b
- [ ] Sé calcular Me global desde Meξ

---

## 🎯 Métricas de Éxito

- ✅ Convergencia Gauss-Seidel en <1000 iteraciones
- ✅ |Tw_o_calc - Tw_o_exp| < 0.1°C para las 4 corridas
- ✅ R² > 0.95 en correlación Sh vs (Re, Sc)
- ✅ Torre de 160 L/s con dimensiones razonables (<10 m)
- ✅ Código sin errores, modular, bien documentado

---

**Tiempo estimado total**: 12-18 días  
**Última actualización**: 02/12/2024  
**¡Éxito! 🚀**
