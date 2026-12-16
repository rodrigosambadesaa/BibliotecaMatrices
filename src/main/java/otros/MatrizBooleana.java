package otros;

import comun.excepciones.DimensionMatrizException;
import comun.excepciones.IndiceMatrizException;
import comun.excepciones.MatrizNoCuadradaException;

import java.math.BigInteger;
import java.util.Arrays;
import java.util.Objects;

/** Matriz sobre el semianillo booleano; no reutiliza aritmética compleja. */
public final class MatrizBooleana {
    private static final BigInteger MAX_INT = BigInteger.valueOf(Integer.MAX_VALUE);
    private final boolean[][] datos;
    private final BigInteger filas;
    private final BigInteger columnas;

    public MatrizBooleana(boolean[][] entrada) {
        Objects.requireNonNull(entrada, "Los datos booleanos no pueden ser null");
        if (entrada.length == 0 || entrada[0] == null || entrada[0].length == 0)
            throw new DimensionMatrizException("Matriz booleana vacía");
        datos = new boolean[entrada.length][entrada[0].length];
        for (int i = 0; i < entrada.length; i++) {
            if (entrada[i] == null || entrada[i].length != datos[0].length)
                throw new DimensionMatrizException("Matriz booleana irregular");
            datos[i] = entrada[i].clone();
        }
        this.filas = BigInteger.valueOf(datos.length);
        this.columnas = BigInteger.valueOf(datos[0].length);
    }

    public static MatrizBooleana cero(int filas, int columnas) {
        validarDimensiones(filas, columnas);
        return new MatrizBooleana(new boolean[filas][columnas]);
    }

    public static MatrizBooleana cero(BigInteger filas, BigInteger columnas) {
        return cero(exactIntDim(filas, "filas"), exactIntDim(columnas, "columnas"));
    }

    public static MatrizBooleana unos(int filas, int columnas) {
        validarDimensiones(filas, columnas);
        boolean[][] r = new boolean[filas][columnas];
        for (int i = 0; i < filas; i++) Arrays.fill(r[i], true);
        return new MatrizBooleana(r);
    }

    public static MatrizBooleana unos(BigInteger filas, BigInteger columnas) {
        return unos(exactIntDim(filas, "filas"), exactIntDim(columnas, "columnas"));
    }

    public static MatrizBooleana identidad(int orden) {
        validarDimensiones(orden, orden);
        boolean[][] r = new boolean[orden][orden];
        for (int i = 0; i < orden; i++) r[i][i] = true;
        return new MatrizBooleana(r);
    }

    public static MatrizBooleana identidad(BigInteger orden) {
        return identidad(exactIntDim(orden, "orden"));
    }

    public int filas() { return filas.intValueExact(); }
    public int columnas() { return columnas.intValueExact(); }
    public BigInteger filasBig() { return filas; }
    public BigInteger columnasBig() { return columnas; }
    public BigInteger numeroElementosBig() { return filas.multiply(columnas); }
    public boolean esCuadrada() { return filas.equals(columnas); }

    public boolean get(int i, int j) {
        if (i < 0 || i >= filas() || j < 0 || j >= columnas()) {
            throw new IndiceMatrizException("Índice (" + i + "," + j + ") fuera de " + filas + "x" + columnas);
        }
        return datos[i][j];
    }

    public boolean get(BigInteger i, BigInteger j) {
        Objects.requireNonNull(i, "Índice de fila null");
        Objects.requireNonNull(j, "Índice de columna null");
        if (i.signum() < 0 || i.compareTo(filas) >= 0 || j.signum() < 0 || j.compareTo(columnas) >= 0) {
            throw new IndiceMatrizException("Índice (" + i + "," + j + ") fuera de " + filas + "x" + columnas);
        }
        return datos[i.intValueExact()][j.intValueExact()];
    }

    public boolean[][] getMatriz() {
        boolean[][] c = new boolean[filas()][];
        for (int i = 0; i < filas(); i++) c[i] = datos[i].clone();
        return c;
    }

    /** Unión elemento a elemento (OR lógico). */
    public MatrizBooleana suma(MatrizBooleana otra) {
        exigirIgual(otra);
        boolean[][] r = new boolean[filas()][columnas()];
        for (int i = 0; i < filas(); i++)
            for (int j = 0; j < columnas(); j++) r[i][j] = datos[i][j] || otra.datos[i][j];
        return new MatrizBooleana(r);
    }

    /** Intersección elemento a elemento (AND lógico / Hadamard booleano). */
    public MatrizBooleana interseccion(MatrizBooleana otra) {
        exigirIgual(otra);
        boolean[][] r = new boolean[filas()][columnas()];
        for (int i = 0; i < filas(); i++)
            for (int j = 0; j < columnas(); j++) r[i][j] = datos[i][j] && otra.datos[i][j];
        return new MatrizBooleana(r);
    }

    /** Diferencia simétrica elemento a elemento (XOR lógico). */
    public MatrizBooleana xor(MatrizBooleana otra) {
        exigirIgual(otra);
        boolean[][] r = new boolean[filas()][columnas()];
        for (int i = 0; i < filas(); i++)
            for (int j = 0; j < columnas(); j++) r[i][j] = datos[i][j] ^ otra.datos[i][j];
        return new MatrizBooleana(r);
    }

    /** Complemento elemento a elemento (NOT lógico). */
    public MatrizBooleana complemento() {
        boolean[][] r = new boolean[filas()][columnas()];
        for (int i = 0; i < filas(); i++)
            for (int j = 0; j < columnas(); j++) r[i][j] = !datos[i][j];
        return new MatrizBooleana(r);
    }

    public MatrizBooleana traspuesta() {
        boolean[][] r = new boolean[columnas()][filas()];
        for (int i = 0; i < filas(); i++)
            for (int j = 0; j < columnas(); j++) r[j][i] = datos[i][j];
        return new MatrizBooleana(r);
    }

    public MatrizBooleana producto(MatrizBooleana otra) {
        Objects.requireNonNull(otra, "La matriz booleana no puede ser null");
        if (columnas() != otra.filas()) throw new DimensionMatrizException("Producto booleano incompatible");
        boolean[][] r = new boolean[filas()][otra.columnas()];
        for (int i = 0; i < filas(); i++)
            for (int k = 0; k < columnas(); k++)
                if (datos[i][k])
                    for (int j = 0; j < otra.columnas(); j++) r[i][j] |= otra.datos[k][j];
        return new MatrizBooleana(r);
    }

    /** Potencia booleana A^n para n >= 0 (con A^0 = I). */
    public MatrizBooleana potencia(int exponente) {
        return potencia(BigInteger.valueOf(exponente));
    }

    /** Potencia booleana A^n para exponentes BigInteger no negativos (con A^0 = I). */
    public MatrizBooleana potencia(BigInteger exponente) {
        exigirCuadrada();
        Objects.requireNonNull(exponente, "El exponente booleano no puede ser null");
        if (exponente.signum() < 0) throw new IllegalArgumentException("El exponente booleano no puede ser negativo");
        MatrizBooleana resultado = identidad(filas());
        MatrizBooleana base = this;
        BigInteger e = exponente;
        while (e.signum() > 0) {
            if (e.testBit(0)) resultado = resultado.producto(base);
            e = e.shiftRight(1);
            if (e.signum() > 0) base = base.producto(base);
        }
        return resultado;
    }

    /** Clausura transitiva estricta (A+) mediante algoritmo de Warshall. */
    public MatrizBooleana clausuraTransitiva() {
        exigirCuadrada();
        boolean[][] r = getMatriz();
        int n = filas();
        for (int k = 0; k < n; k++)
            for (int i = 0; i < n; i++)
                if (r[i][k])
                    for (int j = 0; j < n; j++) r[i][j] |= r[k][j];
        return new MatrizBooleana(r);
    }

    /** Clausura reflexivo-transitiva (A* = I U A+) mediante Warshall. */
    public MatrizBooleana clausuraReflexivoTransitiva() {
        exigirCuadrada();
        boolean[][] r = getMatriz();
        int n = filas();
        for (int i = 0; i < n; i++) r[i][i] = true;
        for (int k = 0; k < n; k++)
            for (int i = 0; i < n; i++)
                if (r[i][k])
                    for (int j = 0; j < n; j++) r[i][j] |= r[k][j];
        return new MatrizBooleana(r);
    }

    public boolean esReflexiva() {
        if (!esCuadrada()) return false;
        for (int i = 0; i < filas(); i++) if (!datos[i][i]) return false;
        return true;
    }

    public boolean esIrreflexiva() {
        if (!esCuadrada()) return false;
        for (int i = 0; i < filas(); i++) if (datos[i][i]) return false;
        return true;
    }

    public boolean esSimetrica() {
        if (!esCuadrada()) return false;
        for (int i = 0; i < filas(); i++)
            for (int j = i + 1; j < columnas(); j++) if (datos[i][j] != datos[j][i]) return false;
        return true;
    }

    public boolean esAntisimetrica() {
        if (!esCuadrada()) return false;
        for (int i = 0; i < filas(); i++)
            for (int j = i + 1; j < columnas(); j++) if (datos[i][j] && datos[j][i]) return false;
        return true;
    }

    public boolean esTransitiva() {
        if (!esCuadrada()) return false;
        return equals(clausuraTransitiva());
    }

    public boolean esEquivalencia() { return esReflexiva() && esSimetrica() && esTransitiva(); }
    public boolean esOrdenParcial() { return esReflexiva() && esAntisimetrica() && esTransitiva(); }

    private void exigirCuadrada() {
        if (!esCuadrada()) throw new MatrizNoCuadradaException("La operación booleana exige matriz cuadrada");
    }

    private void exigirIgual(MatrizBooleana o) {
        Objects.requireNonNull(o, "La matriz booleana no puede ser null");
        if (filas() != o.filas() || columnas() != o.columnas())
            throw new DimensionMatrizException("Dimensiones distintas");
    }

    private static void validarDimensiones(int filas, int columnas) {
        if (filas <= 0 || columnas <= 0)
            throw new DimensionMatrizException("Las dimensiones booleanas deben ser positivas");
    }

    private static int exactIntDim(BigInteger valor, String nombre) {
        Objects.requireNonNull(valor, "La dimensión " + nombre + " no puede ser null");
        if (valor.signum() <= 0 || valor.compareTo(MAX_INT) > 0) {
            throw new DimensionMatrizException("Dimensión booleana " + nombre + "=" + valor + " fuera de rango");
        }
        return valor.intValueExact();
    }

    @Override public boolean equals(Object o) { return o instanceof MatrizBooleana m && Arrays.deepEquals(datos, m.datos); }
    @Override public int hashCode() { return Arrays.deepHashCode(datos); }
    @Override public String toString() { return Arrays.deepToString(datos); }
}
