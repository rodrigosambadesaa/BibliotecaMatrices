package comun;

/** Algoritmos disponibles para la multiplicación matricial bidimensional. */
public enum AlgoritmoMultiplicacion {
    /** Triple bucle clásico O(m·k·n). */
    CLASICO,
    /** Multiplicación por bloques (tiling) para mejorar la localidad de acceso. */
    BLOQUES,
    /** Multiplicación recursiva divide y vencerás partiendo la mayor dimensión. */
    DIVIDE_Y_VENCERAS,
    /** Algoritmo de Winograd clásico que reduce a la mitad las multiplicaciones escalares. */
    WINOGRAD,
    /** Strassen clásico estricto para matrices cuadradas de orden potencia de 2. */
    STRASSEN_POTENCIA_DE_2,
    /** Generalización de Strassen para cualquier tamaño mediante partición par y peeling dinámico. */
    STRASSEN,
    /** Generalización de Strassen mediante relleno con ceros hasta la siguiente potencia de 2. */
    STRASSEN_RELLENO,
    /** Variante Strassen-Winograd (7 productos y 15 sumas/restas por nivel) para cualquier tamaño. */
    STRASSEN_WINOGRAD,
    /** Algoritmo 3M de Gauss para matrices complejas (3 productos reales en lugar de 4). */
    TRES_M
}
