# Análisis de Torre de Enfriamiento

Proyecto de calibración y dimensionamiento de torres de enfriamiento utilizando el modelo de Poppe.

## 📁 Estructura del Proyecto

```
analisis-torre-enfriamiento/
│
├── src/                          # Código fuente
│   ├── core/                     # Módulos fundamentales
│   │   ├── propiedades.py        # Propiedades termofísicas
│   │   ├── propiedades_numba.py  # Propiedades optimizadas (JIT)
│   │   ├── discretizacion.py     # Ecuaciones discretizadas
│   │   └── malla.py              # Estructura de malla 2D
│   │
│   ├── solvers/                  # Algoritmos de solución
│   │   ├── solver.py             # Solver básico (debugging)
│   │   ├── solver_optimizado.py  # Solver con Numba
│   │   └── solver_kernel.py      # Kernel Gauss-Seidel JIT
│   │
│   └── utils/                    # Utilidades
│       └── logger.py             # Sistema de logging
│
├── scripts/                      # Scripts ejecutables
│   ├── calibracion/              # Calibración del modelo
│   │   └── run_calibration.py    # Ejecutar 4 corridas experimentales
│   │
│   └── analisis/                 # Análisis y correlaciones
│       ├── correlacion.py        # Calcular correlación Sh
│       ├── dimensionamiento.py   # Dimensionar torre 160 L/s
│       ├── generar_analisis.py   # Análisis de sensibilidad
│       └── verificar_regresion.py # Validar algoritmo de regresión
│
├── data/                         # Datos de entrada
│   └── experimental/             # Datos experimentales
│       └── corridas_experimentales.json
│
├── output/                       # Resultados generados
│   ├── figuras/                  # Gráficos (PNG, 300 dpi)
│   ├── resultados_calibracion/   # Resultados de calibración
│   ├── resultados_dimensionamiento/ # Resultados de diseño
│   └── logs/                     # Logs de ejecución
│
├── docs/                         # Documentación
│   ├── reportes/                 # Reportes finales
│   │   ├── reporte_final.md      # Reporte principal
│   │   ├── reporte_calibracion.md
│   │   └── justificante_tecnico.md
│   │
│   ├── guias/                    # Guías de referencia
│   │   ├── GUIA_CONTEXTO_LIBRO_KLOPPERS.md
│   │   └── INSTRUCCIONES_AGENTES_DESARROLLO.md
│   │
│   └── QUICK_START.md            # Inicio rápido
│
└── tests/                        # Tests unitarios
    └── test_corrida_1_optimizado.py
```

## 🚀 Inicio Rápido

### 1. Instalación

```bash
# Crear entorno virtual
python3 -m venv .venv
source .venv/bin/activate  # En Windows: .venv\Scripts\activate

# Instalar dependencias
pip install numpy numba matplotlib
```

### 2. Ejecución

#### Calibración (Fase 3)
```bash
cd scripts/calibracion
python run_calibration.py
```

#### Correlación (Fase 4)
```bash
cd scripts/analisis
python correlacion.py
```

#### Dimensionamiento (Fase 5)
```bash
cd scripts/analisis
python dimensionamiento.py
```

#### Análisis de Sensibilidad (Fase 6)
```bash
cd scripts/analisis
python generar_analisis.py
```

## 📊 Resultados Principales

### Calibración
- **Error máximo**: < 0.1 K en las 4 corridas
- **Números de Merkel**: 6.53 - 8.27

### Correlación
- **Modelo**: $Sh = 357.26 \cdot (G_w/G_a)^{1.214}$
- **R²**: 0.9934 (excelente ajuste)

### Dimensionamiento
- **Configuración**: 5 celdas de 6×1×6 m
- **Temperatura salida**: 27.99 °C (cumple ≤ 28 °C)

## 📖 Documentación

- **Reporte Final**: `docs/reportes/reporte_final.md`
- **Justificante Técnico**: `docs/reportes/justificante_tecnico.md`
- **Guía Rápida**: `docs/QUICK_START.md`

## 🔧 Tecnologías

- **Python 3.x**
- **NumPy**: Cálculos numéricos
- **Numba**: Optimización JIT (10-20x speedup)
- **Matplotlib**: Visualización

## 📝 Licencia

Proyecto académico - Universidad de Costa Rica

---

*Última actualización: Diciembre 2025*
