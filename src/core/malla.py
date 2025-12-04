import numpy as np

class Malla:
    """
    Clase para gestionar la malla computacional y los campos 2D.
    Sigue la convención de índices del prompt:
    - i: dirección horizontal (aire), 1..Nx+1
    - j: dirección vertical (agua), 1..Nz+1
    - Los bucles de cálculo van de 2 a Nx+1 (o Nz+1).
    - Los índices 0 se dejan sin usar para mantener consistencia con 1-based indexing si se desea,
      o simplemente se usa 1 como frontera.
    - Tamaño arrays: (Nx+2, Nz+2) para acomodar índices hasta Nx+1 y Nz+1.
    """
    
    def __init__(self, Nx, Nz):
        self.Nx = Nx
        self.Nz = Nz
        
        # Campos principales
        # Dimensiones: (Nx+2, Nz+2)
        self.Gw = np.zeros((Nx+2, Nz+2))
        self.w = np.zeros((Nx+2, Nz+2))
        self.ima = np.zeros((Nx+2, Nz+2))
        self.Tw = np.zeros((Nx+2, Nz+2))
        
        # Campos auxiliares
        self.wsw = np.zeros((Nx+2, Nz+2))
        self.ima_sw = np.zeros((Nx+2, Nz+2))
        self.Lef = np.zeros((Nx+2, Nz+2))
        self.iv = np.zeros((Nx+2, Nz+2)) # Entalpía vapor
        
    def set_frontera_agua(self, Tw_in, Gw_in):
        """
        Establece las condiciones de frontera para la entrada de agua.
        Se asume que el agua entra por j=1 (Top de la torre en este esquema de marcha).
        
        Args:
            Tw_in (float): Temperatura de entrada del agua [K].
            Gw_in (float): Velocidad másica de entrada del agua [kg/m2s].
        """
        # El agua entra por arriba (j=1) y se distribuye en todo x (i=1..Nx+1)
        # Nota: i va de 1 a Nx+1.
        self.Tw[1:self.Nx+2, 1] = Tw_in
        self.Gw[1:self.Nx+2, 1] = Gw_in
        
    def set_frontera_aire(self, w_in, ima_in):
        """
        Establece las condiciones de frontera para la entrada de aire.
        Se asume que el aire entra por i=1 (Izquierda).
        
        Args:
            w_in (float): Humedad específica de entrada [kg/kg].
            ima_in (float): Entalpía de entrada [J/kg].
        """
        # El aire entra por la izquierda (i=1) y se distribuye en todo z (j=1..Nz+1)
        self.w[1, 1:self.Nz+2] = w_in
        self.ima[1, 1:self.Nz+2] = ima_in

    def get_promedios_salida(self):
        """
        Calcula los promedios de salida.
        Agua sale por j=Nz+1.
        Aire sale por i=Nx+1.
        """
        # Promedio de Tw en la salida (j=Nz+1), promediado en x (i=1..Nx+1)
        # Ojo: i=1 es entrada aire, i=Nx+1 es salida aire.
        # El agua cae por toda la sección transversal.
        # Debemos promediar Tw[i, Nz+1] para i=1..Nx+1?
        # Sí, el agua cae en todo x.
        # Excluyendo i=0 (no usado) y tal vez i=1 si es frontera aire puro?
        # En i=1 ya hay interacción?
        # El bucle calcula para i=2..Nx+1.
        # Tw[1, j] no se actualiza en el bucle de i?
        # Revisar algoritmo: "for i in range(2, Nx+2): ... Tw[i,j] = ..."
        # Entonces Tw[1, j] se queda con el valor inicial?
        # Tw[1, j] es la columna de entrada de aire.
        # El agua cae por la entrada de aire también.
        # ¿Tw cambia en i=1?
        # Si el aire entra a i=1, interactúa con el agua en i=1?
        # Usualmente i=1 es la cara de entrada. El volumen de control está entre i=1 e i=2.
        # El nodo i representa una línea vertical.
        # Si usamos diferencias finitas backward:
        # Tw[i] depende de Tw[i] (vertical) y propiedades en medio.
        # Espera, Tw se resuelve verticalmente.
        # Tw[i,j] depende de Tw[i,j-1].
        # Para i=1, ¿calculamos Tw?
        # El bucle dice "for i in range(2, Nx+2)".
        # Entonces para i=1 NO se calcula nada.
        # Esto implica que la columna i=1 es solo condición de frontera del AIRE.
        # ¿Y el agua que cae por i=1?
        # Si el dominio físico empieza en x=0 (i=1) y termina en x=Lx (i=Nx+1).
        # Si i=1 es la frontera, el volumen de control 1 está entre i=1 e i=2?
        # Backward diff: (w[i] - w[i-1])/dx.
        # Entonces w[i] es el valor en el nodo i.
        # El nodo i=2 usa w[2] y w[1].
        # El dominio de cálculo es i=2..Nx+1.
        # Entonces la salida de agua es el promedio de Tw[i, Nz+1] para i=2..Nx+1.
        
        Tw_out = np.mean(self.Tw[2:self.Nx+2, self.Nz+1])
        
        # Para el aire, la salida es i=Nx+1.
        # Promediamos en z (j=2..Nz+1)?
        # El aire sale por la cara derecha.
        # Promedio ponderado por masa? O simple?
        # Usualmente promedio simple o ponderado por flujo si varía. Ga es constante.
        Ta_out_mean = 0.0 # No trackeamos Ta explícitamente en la malla, solo Tw.
        # Pero podemos derivar Ta de ima y w.
        
        return Tw_out
