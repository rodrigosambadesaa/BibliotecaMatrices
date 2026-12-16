package comun;

import ch.obermuhlner.math.big.BigComplex;

import java.math.BigDecimal;
import java.math.BigInteger;
import java.math.MathContext;

/** Vista pública de solo lectura que permite compartir algoritmos sin compartir almacenamiento. */
public interface MatrizCompleja {
    int filas();
    int columnas();
    default BigInteger filasBig() { return BigInteger.valueOf(filas()); }
    default BigInteger columnasBig() { return BigInteger.valueOf(columnas()); }
    default BigInteger numeroElementosBig() { return filasBig().multiply(columnasBig()); }
    BigComplex get(int fila, int columna);
    default BigComplex get(BigInteger fila, BigInteger columna) {
        return get(fila.intValueExact(), columna.intValueExact());
    }
    MathContext mathContext();
    BigDecimal tolerancia();
    array.Matriz comoMatrizArray();
    lista.Matriz comoMatrizLista();
}
