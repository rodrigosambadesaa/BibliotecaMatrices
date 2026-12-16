package comun;

import ch.obermuhlner.math.big.BigComplex;

import java.math.BigDecimal;
import java.math.BigInteger;
import java.math.MathContext;

/**
 * Vista de solo lectura de una matriz compleja tridimensional.
 * El orden de los ejes es siempre {@code [capa][fila][columna]}.
 */
public interface Matriz3DCompleja {
    int capas();
    int filas();
    int columnas();
    default BigInteger capasBig() { return BigInteger.valueOf(capas()); }
    default BigInteger filasBig() { return BigInteger.valueOf(filas()); }
    default BigInteger columnasBig() { return BigInteger.valueOf(columnas()); }
    default BigInteger numeroElementosBig() { return capasBig().multiply(filasBig()).multiply(columnasBig()); }
    BigComplex get(int capa, int fila, int columna);
    default BigComplex get(BigInteger capa, BigInteger fila, BigInteger columna) {
        return get(capa.intValueExact(), fila.intValueExact(), columna.intValueExact());
    }
    MathContext mathContext();
    BigDecimal tolerancia();
    array.Matriz3D comoMatriz3DArray();
    lista.Matriz3D comoMatriz3DLista();
}
