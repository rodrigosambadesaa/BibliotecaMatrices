package otros;

import comun.excepciones.DimensionMatrizException;
import comun.excepciones.IndiceMatrizException;
import comun.excepciones.MatrizNoCuadradaException;
import comun.excepciones.MatrizSingularException;
import comun.excepciones.OperacionNoDefinidaException;

import java.math.BigInteger;
import java.util.Arrays;
import java.util.Objects;

/**
 * Matriz sobre el cuerpo primo F_p. El constructor verifica primalidad y todas
 * las operaciones normalizan residuos a [0, p) usando aritmética de 64 bits
 * para evitar desbordamientos en módulos primos grandes.
 */
public final class MatrizModular {
    private static final BigInteger MAX_INT = BigInteger.valueOf(Integer.MAX_VALUE);
    private final int[][] datos;
    private final BigInteger filas;
    private final BigInteger columnas;
    private final int modulo;

    public MatrizModular(int[][] entrada, int modulo) {
        Objects.requireNonNull(entrada, "Los datos modulares no pueden ser null");
        if (!esPrimo(modulo)) throw new OperacionNoDefinidaException("El módulo debe ser primo");
        if (entrada.length == 0 || entrada[0] == null || entrada[0].length == 0)
            throw new DimensionMatrizException("Matriz modular vacía");
        this.modulo = modulo;
        datos = new int[entrada.length][entrada[0].length];
        for (int i = 0; i < entrada.length; i++) {
            if (entrada[i] == null || entrada[i].length != datos[0].length)
                throw new DimensionMatrizException("Matriz modular irregular");
            for (int j = 0; j < datos[i].length; j++) datos[i][j] = normalizar(entrada[i][j]);
        }
        this.filas = BigInteger.valueOf(datos.length);
        this.columnas = BigInteger.valueOf(datos[0].length);
    }

    public static MatrizModular cero(int filas, int columnas, int modulo) {
        if (filas <= 0 || columnas <= 0) throw new DimensionMatrizException("Dimensiones modulares inválidas");
        return new MatrizModular(new int[filas][columnas], modulo);
    }

    public static MatrizModular cero(BigInteger filas, BigInteger columnas, int modulo) {
        return cero(exactIntDim(filas, "filas"), exactIntDim(columnas, "columnas"), modulo);
    }

    public static MatrizModular identidad(int orden, int modulo) {
        if (orden <= 0) throw new DimensionMatrizException("El orden modular debe ser positivo");
        int[][] r = new int[orden][orden];
        for (int i = 0; i < orden; i++) r[i][i] = 1;
        return new MatrizModular(r, modulo);
    }

    public static MatrizModular identidad(BigInteger orden, int modulo) {
        return identidad(exactIntDim(orden, "orden"), modulo);
    }

    public int filas() { return filas.intValueExact(); }
    public int columnas() { return columnas.intValueExact(); }
    public BigInteger filasBig() { return filas; }
    public BigInteger columnasBig() { return columnas; }
    public BigInteger numeroElementosBig() { return filas.multiply(columnas); }
    public int modulo() { return modulo; }
    public boolean esCuadrada() { return filas.equals(columnas); }

    public int get(int i, int j) {
        if (i < 0 || i >= filas() || j < 0 || j >= columnas()) {
            throw new IndiceMatrizException("Índice (" + i + "," + j + ") fuera de " + filas + "x" + columnas);
        }
        return datos[i][j];
    }

    public int get(BigInteger i, BigInteger j) {
        Objects.requireNonNull(i, "Índice de fila null");
        Objects.requireNonNull(j, "Índice de columna null");
        if (i.signum() < 0 || i.compareTo(filas) >= 0 || j.signum() < 0 || j.compareTo(columnas) >= 0) {
            throw new IndiceMatrizException("Índice (" + i + "," + j + ") fuera de " + filas + "x" + columnas);
        }
        return datos[i.intValueExact()][j.intValueExact()];
    }

    public int[][] getMatriz() {
        int[][] c = new int[filas()][];
        for (int i = 0; i < filas(); i++) c[i] = datos[i].clone();
        return c;
    }

    public MatrizModular suma(MatrizModular otra) {
        exigirCompatible(otra, true);
        int[][] r = new int[filas()][columnas()];
        for (int i = 0; i < filas(); i++)
            for (int j = 0; j < columnas(); j++)
                r[i][j] = normalizar((long) datos[i][j] + otra.datos[i][j]);
        return new MatrizModular(r, modulo);
    }

    public MatrizModular resta(MatrizModular otra) {
        exigirCompatible(otra, true);
        int[][] r = new int[filas()][columnas()];
        for (int i = 0; i < filas(); i++)
            for (int j = 0; j < columnas(); j++)
                r[i][j] = normalizar((long) datos[i][j] - otra.datos[i][j]);
        return new MatrizModular(r, modulo);
    }

    public MatrizModular opuesta() {
        int[][] r = new int[filas()][columnas()];
        for (int i = 0; i < filas(); i++)
            for (int j = 0; j < columnas(); j++) r[i][j] = normalizar(-(long) datos[i][j]);
        return new MatrizModular(r, modulo);
    }

    public MatrizModular productoEscalar(int escalar) {
        return productoEscalar(BigInteger.valueOf(escalar));
    }

    public MatrizModular productoEscalar(BigInteger escalar) {
        Objects.requireNonNull(escalar, "El escalar modular no puede ser null");
        long e = escalar.mod(BigInteger.valueOf(modulo)).longValueExact();
        int[][] r = new int[filas()][columnas()];
        for (int i = 0; i < filas(); i++)
            for (int j = 0; j < columnas(); j++) r[i][j] = normalizar(datos[i][j] * e);
        return new MatrizModular(r, modulo);
    }

    public MatrizModular traspuesta() {
        int[][] r = new int[columnas()][filas()];
        for (int i = 0; i < filas(); i++)
            for (int j = 0; j < columnas(); j++) r[j][i] = datos[i][j];
        return new MatrizModular(r, modulo);
    }

    public int traza() {
        exigirCuadrada();
        long suma = 0;
        for (int i = 0; i < filas(); i++) suma = normalizar(suma + datos[i][i]);
        return (int) suma;
    }

    public MatrizModular producto(MatrizModular otra) {
        exigirCompatible(otra, false);
        if (columnas() != otra.filas()) throw new DimensionMatrizException("Producto modular incompatible");
        int[][] r = new int[filas()][otra.columnas()];
        for (int i = 0; i < filas(); i++)
            for (int j = 0; j < otra.columnas(); j++) {
                long acum = 0;
                for (int k = 0; k < columnas(); k++) {
                    acum = normalizar(acum + (long) datos[i][k] * otra.datos[k][j]);
                }
                r[i][j] = (int) acum;
            }
        return new MatrizModular(r, modulo);
    }

    public MatrizModular potencia(int exponente) {
        return potencia(BigInteger.valueOf(exponente));
    }

    /** Potencia modular A^exponente en F_p para exponentes enteros de precisión arbitraria. */
    public MatrizModular potencia(BigInteger exponente) {
        exigirCuadrada();
        Objects.requireNonNull(exponente, "El exponente modular no puede ser null");
        if (exponente.signum() < 0) return inversa().potencia(exponente.negate());
        MatrizModular resultado = identidad(filas(), modulo);
        MatrizModular base = this;
        BigInteger e = exponente;
        while (e.signum() > 0) {
            if (e.testBit(0)) resultado = resultado.producto(base);
            e = e.shiftRight(1);
            if (e.signum() > 0) base = base.producto(base);
        }
        return resultado;
    }

    public int determinante() {
        exigirCuadrada();
        int[][] a = getMatriz();
        long det = 1;
        for (int k = 0; k < filas(); k++) {
            int p = k;
            while (p < filas() && a[p][k] == 0) p++;
            if (p == filas()) return 0;
            if (p != k) {
                int[] t = a[p];
                a[p] = a[k];
                a[k] = t;
                det = normalizar(-det);
            }
            det = normalizar(det * a[k][k]);
            int inv = inverso(a[k][k]);
            for (int i = k + 1; i < filas(); i++) {
                long f = normalizar((long) a[i][k] * inv);
                for (int j = k; j < columnas(); j++) {
                    a[i][j] = normalizar(a[i][j] - f * a[k][j]);
                }
            }
        }
        return (int) det;
    }

    public int rango() { return gauss().pivotes; }
    public MatrizModular gaussReducida() { return new MatrizModular(gauss().datos, modulo); }

    public MatrizModular inversa() {
        exigirCuadrada();
        int n = filas();
        int[][] aug = new int[n][2 * n];
        for (int i = 0; i < n; i++) {
            System.arraycopy(datos[i], 0, aug[i], 0, n);
            aug[i][n + i] = 1;
        }
        ResultadoGauss g = gauss(aug, n);
        if (g.pivotes != n) throw new MatrizSingularException("Matriz singular módulo " + modulo);
        int[][] inv = new int[n][n];
        for (int i = 0; i < n; i++) System.arraycopy(g.datos[i], n, inv[i], 0, n);
        return new MatrizModular(inv, modulo);
    }

    /** Resuelve el sistema A X = B sobre F_p cuando A es cuadrada invertible. */
    public MatrizModular resolverSistema(MatrizModular b) {
        exigirCuadrada();
        exigirCompatible(b, false);
        if (b.filas() != filas()) throw new DimensionMatrizException("Dimensiones incompatibles en sistema modular");
        int n = filas();
        int m = b.columnas();
        int[][] aug = new int[n][n + m];
        for (int i = 0; i < n; i++) {
            System.arraycopy(datos[i], 0, aug[i], 0, n);
            System.arraycopy(b.datos[i], 0, aug[i], n, m);
        }
        ResultadoGauss g = gauss(aug, n);
        if (g.pivotes != n) throw new MatrizSingularException("Sistema modular con matriz singular módulo " + modulo);
        int[][] x = new int[n][m];
        for (int i = 0; i < n; i++) System.arraycopy(g.datos[i], n, x[i], 0, m);
        return new MatrizModular(x, modulo);
    }

    public boolean verificarInversa(MatrizModular candidata) {
        Objects.requireNonNull(candidata, "La matriz candidata no puede ser null");
        if (!esCuadrada() || !candidata.esCuadrada() || filas() != candidata.filas() || modulo != candidata.modulo)
            return false;
        MatrizModular id = identidad(filas(), modulo);
        return producto(candidata).equals(id) && candidata.producto(this).equals(id);
    }

    private ResultadoGauss gauss() { return gauss(getMatriz(), columnas()); }

    private ResultadoGauss gauss(int[][] a, int columnasPivote) {
        int fila = 0;
        for (int col = 0; col < columnasPivote && fila < a.length; col++) {
            int p = fila;
            while (p < a.length && a[p][col] == 0) p++;
            if (p == a.length) continue;
            int[] t = a[p];
            a[p] = a[fila];
            a[fila] = t;
            long inv = inverso(a[fila][col]);
            for (int j = col; j < a[0].length; j++) a[fila][j] = normalizar(a[fila][j] * inv);
            for (int i = 0; i < a.length; i++) {
                if (i != fila && a[i][col] != 0) {
                    long f = a[i][col];
                    for (int j = col; j < a[0].length; j++) {
                        a[i][j] = normalizar(a[i][j] - f * a[fila][j]);
                    }
                }
            }
            fila++;
        }
        return new ResultadoGauss(a, fila);
    }

    private int inverso(int a) {
        long t = 0, nt = 1, r = modulo, nr = normalizar(a);
        while (nr != 0) {
            long q = r / nr;
            long x = t - q * nt;
            t = nt;
            nt = x;
            x = r - q * nr;
            r = nr;
            nr = x;
        }
        if (r != 1) throw new OperacionNoDefinidaException("Elemento no invertible módulo " + modulo);
        return normalizar(t);
    }

    private int normalizar(long x) { return Math.floorMod(x, modulo); }

    private void exigirCuadrada() {
        if (!esCuadrada()) throw new MatrizNoCuadradaException("La operación modular exige matriz cuadrada");
    }

    private void exigirCompatible(MatrizModular o, boolean dimensiones) {
        Objects.requireNonNull(o, "La matriz modular no puede ser null");
        if (modulo != o.modulo) throw new OperacionNoDefinidaException("Módulos distintos: " + modulo + " y " + o.modulo);
        if (dimensiones && (filas() != o.filas() || columnas() != o.columnas()))
            throw new DimensionMatrizException("Matrices modulares de dimensiones distintas");
    }

    private static boolean esPrimo(int n) {
        if (n < 2) return false;
        for (int i = 2; (long) i * i <= n; i++) if (n % i == 0) return false;
        return true;
    }

    private static int exactIntDim(BigInteger valor, String nombre) {
        Objects.requireNonNull(valor, "La dimensión " + nombre + " no puede ser null");
        if (valor.signum() <= 0 || valor.compareTo(MAX_INT) > 0) {
            throw new DimensionMatrizException("Dimensión modular " + nombre + "=" + valor + " fuera de rango");
        }
        return valor.intValueExact();
    }

    private record ResultadoGauss(int[][] datos, int pivotes) {}

    @Override public boolean equals(Object o) {
        return o instanceof MatrizModular m && modulo == m.modulo && Arrays.deepEquals(datos, m.datos);
    }
    @Override public int hashCode() { return 31 * modulo + Arrays.deepHashCode(datos); }
    @Override public String toString() { return Arrays.deepToString(datos) + " (mod " + modulo + ')'; }
}
