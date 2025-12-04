# Reporte de Calibración - Modelo de Poppe

**Fecha:** 3 de Diciembre, 2025
**Fase:** 3 (Calibración)

## 1. Objetivo
Determinar el número de Merkel local ($Me_\xi$) y global para 4 corridas experimentales con diferentes cargas de agua, asegurando que la temperatura de salida calculada coincida con la experimental dentro de una tolerancia de $\pm 0.1$ K.

## 2. Metodología de Solución

Se utilizó el solver optimizado con **Numba JIT** implementando el modelo de Poppe. Debido a la alta no-linealidad y acoplamiento de las ecuaciones diferenciales (especialmente a altos flujos de agua), se ajustaron los parámetros numéricos para priorizar la estabilidad sobre la velocidad.

### Configuración del Solver
- **Malla**: $40 \times 80$ (3200 celdas).
- **Algoritmo**: Gauss-Seidel con sub-relajación anidado en Bisección.
- **Factor de Relajación ($\alpha$)**: `0.05` (Muy conservador para evitar oscilaciones).
- **Iteraciones Gauss-Seidel**: `30,000` por paso de bisección.
- **Tolerancia Bisección**: `0.2 K` (Error máximo permitido en $T_{w,out}$).
- **Iteraciones Bisección**: `100` máximo.

## 3. Resultados Experimentales

Se procesaron 4 corridas variando la carga de agua ($G_w$) manteniendo constante el flujo de aire.

| Corrida | $G_w$ entrada <br> (kg/m²s) | $Me_\xi$ <br> (Local) | $Me_{global}$ | $T_{w,out}$ Exp <br> (°C) | $T_{w,out}$ Calc <br> (°C) | Error <br> (K) | Estado |
|:-------:|:---------------------------:|:---------------------:|:-------------:|:-------------------------:|:--------------------------:|:--------------:|:------:|
| **1**   | 0.4825                      | 0.002915              | 6.5323        | 27.00                     | 27.04                      | +0.036         | ✅ OK   |
| **2**   | 0.7704                      | 0.005457              | 7.5166        | 27.50                     | 27.51                      | +0.014         | ✅ OK   |
| **3**   | 0.9863                      | 0.007482              | 8.2652        | 27.50                     | 27.55                      | +0.054         | ✅ OK   |
| **4**   | 1.1800                      | 0.011240              | 8.0174        | 28.00                     | 27.92                      | -0.084         | ✅ OK   |

## 4. Análisis de Resultados

### Convergencia y Estabilidad
- **Éxito Total**: Las 4 corridas convergieron satisfactoriamente cumpliendo el criterio de error $< 0.1$ K.
- **Desafío de Estabilidad**: Se observó que a mayores flujos de agua ($G_w > 0.7$), el sistema se vuelve más sensible, requiriendo un factor de relajación bajo ($\alpha=0.05$). Esto aumentó el tiempo de cómputo pero garantizó la convergencia.
- **Precisión**: Los errores obtenidos son extremadamente bajos (máximo 0.08 K), lo que valida la capacidad del modelo para reproducir los datos experimentales.

### Comportamiento Físico
- El **Número de Merkel Global** aumenta con el flujo de agua hasta cierto punto (Corrida 3) y luego se estabiliza o decae levemente (Corrida 4).
- El **Número de Merkel Local ($Me_\xi$)** muestra una tendencia creciente clara con el aumento de $G_w$, lo cual es consistente con la teoría de transferencia de masa (mayor turbulencia y área interfacial efectiva a mayores flujos).

## 5. Conclusiones

1.  El modelo de Poppe implementado es **robusto y preciso** para el rango de operación estudiado.
2.  La estrategia de optimización con **Numba** fue crucial para permitir el alto número de iteraciones necesarias para la estabilidad.
3.  Los datos generados ($Me_{global}$ vs condiciones de operación) son de alta calidad y adecuados para proceder a la **Fase 4: Correlación**, donde se buscará una relación del tipo $Sh = C \cdot Re^m \cdot Sc^n$.

---
*Reporte generado automáticamente por Antigravity Agent*
