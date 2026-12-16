package comun;

import ch.obermuhlner.math.big.BigComplex;
import ch.obermuhlner.math.big.BigComplexMath;
import comun.excepciones.DimensionMatrizException;
import comun.excepciones.DivisionPorCeroException;
import comun.excepciones.IndiceMatrizException;
import comun.excepciones.MatrizNoCuadradaException;
import comun.excepciones.MatrizNoHermiticaException;
import comun.excepciones.MatrizSingularException;
import comun.excepciones.NoDefinidaPositivaException;
import comun.excepciones.OperacionNoDefinidaException;
import comun.resultados.ResultadoEliminacion;
import comun.resultados.ResultadoAutovalor;
import comun.resultados.ResultadoDiagonalizacion;
import comun.resultados.ResultadoIterativo;
import comun.resultados.ResultadoLU;
import comun.resultados.ResultadoQR;
import comun.resultados.ResultadoSVD;
import comun.resultados.ResultadoSistema;
import comun.resultados.TipoSolucion;

import java.math.BigDecimal;
import java.math.BigInteger;
import java.math.MathContext;
import java.math.RoundingMode;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Objects;
import java.util.Random;
import java.util.Set;
import java.util.function.BinaryOperator;
import java.util.function.UnaryOperator;

import static comun.Complejos.ONE;
import static comun.Complejos.ZERO;

/**
 * Núcleo genérico inmutable de los algoritmos. Las subclases conservan su
 * almacenamiento exigido y únicamente exponen acceso por valor. Se rechazan
 * dimensiones nulas para evitar estados 0×n no representables por arrays;
 * todos los cálculos se redondean con el contexto de la matriz receptora y no
 * se permite combinar matrices con contextos distintos.
 *
 * @param <M> tipo concreto del resultado
 */
public abstract class AbstractMatriz<M extends AbstractMatriz<M>> implements MatrizCompleja {
    private static final BigInteger MAX_INT = BigInteger.valueOf(Integer.MAX_VALUE);
    private final BigInteger filas;
    private final BigInteger columnas;
    private final MathContext mathContext;
    private final BigDecimal tolerancia;

    protected AbstractMatriz(int filas, int columnas, MathContext mathContext, BigDecimal tolerancia) {
        this(BigInteger.valueOf(filas), BigInteger.valueOf(columnas), mathContext, tolerancia);
    }

    protected AbstractMatriz(BigInteger filas, BigInteger columnas, MathContext mathContext, BigDecimal tolerancia) {
        Objects.requireNonNull(filas, "El número de filas no puede ser null");
        Objects.requireNonNull(columnas, "El número de columnas no puede ser null");
        if (filas.signum() <= 0 || columnas.signum() <= 0) {
            throw new DimensionMatrizException("Las dimensiones deben ser positivas: " + filas + "x" + columnas);
        }
        this.filas = filas;
        this.columnas = columnas;
        this.mathContext = Objects.requireNonNull(mathContext, "El MathContext no puede ser null");
        if (mathContext.getPrecision() == 0) {
            throw new IllegalArgumentException("No se admite MathContext.UNLIMITED; especifique una precisión finita");
        }
        Complejos.validarTolerancia(tolerancia);
        this.tolerancia = tolerancia;
    }

    protected abstract M crear(BigComplex[][] datos, MathContext contexto, BigDecimal tol);

    protected static int exactIntDimension(BigInteger valor, String nombre) {
        Objects.requireNonNull(valor, "La dimensión " + nombre + " no puede ser null");
        if (valor.signum() <= 0 || valor.compareTo(MAX_INT) > 0) {
            throw new DimensionMatrizException("La dimensión " + nombre + "=" + valor
                    + " excede el rango denso [1, Integer.MAX_VALUE]; use dispersa.Matriz para dimensiones arbitrarias");
        }
        return valor.intValueExact();
    }

    protected static int exactIntIndice(BigInteger indice, BigInteger limite, String nombre) {
        Objects.requireNonNull(indice, "El índice " + nombre + " no puede ser null");
        if (indice.signum() < 0 || indice.compareTo(limite) >= 0) {
            throw new IndiceMatrizException("Índice " + nombre + "=" + indice + " fuera de [0, " + limite + ")");
        }
        if (indice.compareTo(MAX_INT) > 0) {
            throw new DimensionMatrizException("Índice " + nombre + "=" + indice + " excede Integer.MAX_VALUE");
        }
        return indice.intValueExact();
    }

    @Override public final int filas() { return exactIntDimension(filas, "filas"); }
    @Override public final int columnas() { return exactIntDimension(columnas, "columnas"); }
    @Override public final BigInteger filasBig() { return filas; }
    @Override public final BigInteger columnasBig() { return columnas; }
    public final int getFilas() { return filas(); }
    public final int getColumnas() { return columnas(); }
    public final BigInteger getFilasBig() { return filas; }
    public final BigInteger getColumnasBig() { return columnas; }
    @Override public final BigInteger numeroElementosBig() { return filas.multiply(columnas); }
    @Override public final MathContext mathContext() { return mathContext; }
    @Override public final BigDecimal tolerancia() { return tolerancia; }
    public final boolean esCuadrada() { return filas.equals(columnas); }
    public final boolean esRectangular() { return !filas.equals(columnas); }
    public final boolean esMatrizFila() { return filas.equals(BigInteger.ONE); }
    public final boolean esMatrizColumna() { return columnas.equals(BigInteger.ONE); }
    public final BigComplex obtener(int fila, int columna) { return get(fila, columna); }
    @Override public final BigComplex get(BigInteger fila, BigInteger columna) {
        return get(exactIntIndice(fila, filas, "fila"), exactIntIndice(columna, columnas, "columna"));
    }
    public final BigComplex obtener(BigInteger fila, BigInteger columna) { return get(fila, columna); }

    protected final void validarIndice(int fila, int columna) {
        if (fila < 0 || fila >= filas() || columna < 0 || columna >= columnas()) {
            throw new IndiceMatrizException("Índice (" + fila + "," + columna + ") fuera de " + filas() + "x" + columnas());
        }
    }

    protected final BigComplex r(BigComplex valor) {
        return valor.round(mathContext);
    }

    protected final boolean cero(BigComplex valor) {
        return Complejos.esCero(valor, tolerancia, mathContext);
    }

    protected final void mismaPolitica(MatrizCompleja otra) {
        Objects.requireNonNull(otra, "La matriz no puede ser null");
        if (!mathContext.equals(otra.mathContext()) || tolerancia.compareTo(otra.tolerancia()) != 0) {
            throw new OperacionNoDefinidaException("No se mezclan silenciosamente políticas de precisión distintas");
        }
    }

    protected final void mismasDimensiones(MatrizCompleja otra) {
        mismaPolitica(otra);
        if (filas() != otra.filas() || columnas() != otra.columnas()) {
            throw new DimensionMatrizException("Dimensiones incompatibles: " + filas() + "x" + columnas()
                    + " y " + otra.filas() + "x" + otra.columnas());
        }
    }

    protected final void exigirCuadrada() {
        if (!esCuadrada()) {
            throw new MatrizNoCuadradaException("La operación requiere matriz cuadrada, no " + filas() + "x" + columnas());
        }
    }

    protected final BigComplex[][] copiaDatos() {
        BigComplex[][] copia = new BigComplex[filas()][columnas()];
        for (int i = 0; i < filas(); i++) {
            for (int j = 0; j < columnas(); j++) {
                copia[i][j] = get(i, j);
            }
        }
        return copia;
    }

    public final BigComplex[][] getMatriz() { return copiaDatos(); }

    public final ArrayList<ArrayList<BigComplex>> comoListaProfunda() {
        ArrayList<ArrayList<BigComplex>> salida = new ArrayList<>(filas());
        for (int i = 0; i < filas(); i++) {
            ArrayList<BigComplex> fila = new ArrayList<>(columnas());
            Collections.addAll(fila, obtenerFila(i));
            salida.add(fila);
        }
        return salida;
    }

    public final array.Matriz comoMatrizArray() {
        return new array.Matriz(this, mathContext, tolerancia);
    }

    public final lista.Matriz comoMatrizLista() {
        return new lista.Matriz(this, mathContext, tolerancia);
    }

    public final dispersa.Matriz comoMatrizDispersa() {
        return new dispersa.Matriz(this, mathContext, tolerancia);
    }

    public final BigComplex[] obtenerFila(int i) {
        validarIndice(i, 0);
        BigComplex[] salida = new BigComplex[columnas()];
        for (int j = 0; j < columnas(); j++) salida[j] = get(i, j);
        return salida;
    }

    public final BigComplex[] obtenerColumna(int j) {
        validarIndice(0, j);
        BigComplex[] salida = new BigComplex[filas()];
        for (int i = 0; i < filas(); i++) salida[i] = get(i, j);
        return salida;
    }

    public final M conElemento(int fila, int columna, BigComplex valor) {
        validarIndice(fila, columna);
        BigComplex[][] d = copiaDatos();
        d[fila][columna] = r(Objects.requireNonNull(valor, "El valor no puede ser null"));
        return crear(d, mathContext, tolerancia);
    }

    public final M conElemento(BigInteger fila, BigInteger columna, BigComplex valor) {
        return conElemento(exactIntIndice(fila, filas, "fila"), exactIntIndice(columna, columnas, "columna"), valor);
    }

    public final M conFila(int fila, BigComplex[] valores) {
        validarIndice(fila, 0);
        Objects.requireNonNull(valores, "La fila no puede ser null");
        if (valores.length != columnas()) throw new DimensionMatrizException("Longitud de fila incorrecta");
        BigComplex[][] d = copiaDatos();
        for (int j = 0; j < columnas(); j++) d[fila][j] = r(Objects.requireNonNull(valores[j]));
        return crear(d, mathContext, tolerancia);
    }

    public final M conColumna(int columna, BigComplex[] valores) {
        validarIndice(0, columna);
        Objects.requireNonNull(valores, "La columna no puede ser null");
        if (valores.length != filas()) throw new DimensionMatrizException("Longitud de columna incorrecta");
        BigComplex[][] d = copiaDatos();
        for (int i = 0; i < filas(); i++) d[i][columna] = r(Objects.requireNonNull(valores[i]));
        return crear(d, mathContext, tolerancia);
    }

    /** Submatriz con límites desde inclusivos y hasta exclusivos. */
    public final M submatriz(int filaDesde, int filaHasta, int columnaDesde, int columnaHasta) {
        if (filaDesde < 0 || filaHasta > filas() || columnaDesde < 0 || columnaHasta > columnas()
                || filaDesde >= filaHasta || columnaDesde >= columnaHasta) {
            throw new IndiceMatrizException("Intervalo de submatriz inválido");
        }
        BigComplex[][] d = new BigComplex[filaHasta - filaDesde][columnaHasta - columnaDesde];
        for (int i = filaDesde; i < filaHasta; i++)
            for (int j = columnaDesde; j < columnaHasta; j++)
                d[i - filaDesde][j - columnaDesde] = get(i, j);
        return crear(d, mathContext, tolerancia);
    }

    public final M submatriz(BigInteger filaDesde, BigInteger filaHasta,
                             BigInteger columnaDesde, BigInteger columnaHasta) {
        Objects.requireNonNull(filaDesde); Objects.requireNonNull(filaHasta);
        Objects.requireNonNull(columnaDesde); Objects.requireNonNull(columnaHasta);
        if (filaDesde.signum() < 0 || filaHasta.compareTo(filas) > 0
                || columnaDesde.signum() < 0 || columnaHasta.compareTo(columnas) > 0
                || filaDesde.compareTo(filaHasta) >= 0 || columnaDesde.compareTo(columnaHasta) >= 0) {
            throw new IndiceMatrizException("Intervalo de submatriz inválido");
        }
        return submatriz(filaDesde.intValueExact(), filaHasta.intValueExact(),
                columnaDesde.intValueExact(), columnaHasta.intValueExact());
    }

    public final M extraerFilas(int... indices) {
        Objects.requireNonNull(indices);
        if (indices.length == 0) throw new DimensionMatrizException("Debe extraerse alguna fila");
        BigComplex[][] d = new BigComplex[indices.length][columnas()];
        for (int i = 0; i < indices.length; i++) {
            validarIndice(indices[i], 0);
            d[i] = obtenerFila(indices[i]);
        }
        return crear(d, mathContext, tolerancia);
    }

    public final M extraerColumnas(int... indices) {
        Objects.requireNonNull(indices);
        if (indices.length == 0) throw new DimensionMatrizException("Debe extraerse alguna columna");
        BigComplex[][] d = new BigComplex[filas()][indices.length];
        for (int j = 0; j < indices.length; j++) {
            validarIndice(0, indices[j]);
            for (int i = 0; i < filas(); i++) d[i][j] = get(i, indices[j]);
        }
        return crear(d, mathContext, tolerancia);
    }

    public final M eliminarFila(int fila) {
        if (filas() == 1) throw new DimensionMatrizException("No se admite una matriz sin filas");
        validarIndice(fila, 0);
        int[] idx = new int[filas() - 1];
        for (int i = 0, k = 0; i < filas(); i++) if (i != fila) idx[k++] = i;
        return extraerFilas(idx);
    }

    public final M eliminarColumna(int columna) {
        if (columnas() == 1) throw new DimensionMatrizException("No se admite una matriz sin columnas");
        validarIndice(0, columna);
        int[] idx = new int[columnas() - 1];
        for (int j = 0, k = 0; j < columnas(); j++) if (j != columna) idx[k++] = j;
        return extraerColumnas(idx);
    }

    public final M eliminarFilaYColumna(int fila, int columna) {
        return eliminarFila(fila).eliminarColumna(columna);
    }

    public final M concatenarHorizontal(MatrizCompleja otra) {
        mismaPolitica(otra);
        if (filas() != otra.filas()) throw new DimensionMatrizException("Las filas deben coincidir");
        BigComplex[][] d = new BigComplex[filas()][columnas() + otra.columnas()];
        for (int i = 0; i < filas(); i++) {
            for (int j = 0; j < columnas(); j++) d[i][j] = get(i, j);
            for (int j = 0; j < otra.columnas(); j++) d[i][columnas() + j] = otra.get(i, j);
        }
        return crear(d, mathContext, tolerancia);
    }

    public final M concatenarVertical(MatrizCompleja otra) {
        mismaPolitica(otra);
        if (columnas() != otra.columnas()) throw new DimensionMatrizException("Las columnas deben coincidir");
        BigComplex[][] d = new BigComplex[filas() + otra.filas()][columnas()];
        for (int i = 0; i < filas(); i++) d[i] = obtenerFila(i);
        for (int i = 0; i < otra.filas(); i++)
            for (int j = 0; j < columnas(); j++) d[filas() + i][j] = otra.get(i, j);
        return crear(d, mathContext, tolerancia);
    }

    public final M insertarFila(int posicion, BigComplex[] valores) {
        if (posicion < 0 || posicion > filas()) throw new IndiceMatrizException("Posición de fila inválida");
        if (valores == null || valores.length != columnas()) throw new DimensionMatrizException("Fila incompatible");
        BigComplex[][] d = new BigComplex[filas() + 1][columnas()];
        for (int i = 0, k = 0; i < d.length; i++) {
            if (i == posicion) {
                for (int j = 0; j < columnas(); j++) d[i][j] = r(Objects.requireNonNull(valores[j]));
            } else d[i] = obtenerFila(k++);
        }
        return crear(d, mathContext, tolerancia);
    }

    public final M insertarColumna(int posicion, BigComplex[] valores) {
        if (posicion < 0 || posicion > columnas()) throw new IndiceMatrizException("Posición de columna inválida");
        if (valores == null || valores.length != filas()) throw new DimensionMatrizException("Columna incompatible");
        BigComplex[][] d = new BigComplex[filas()][columnas() + 1];
        for (int i = 0; i < filas(); i++) {
            for (int j = 0, k = 0; j < d[i].length; j++) {
                d[i][j] = j == posicion ? r(Objects.requireNonNull(valores[i])) : get(i, k++);
            }
        }
        return crear(d, mathContext, tolerancia);
    }

    public final M redimensionar(int nuevasFilas, int nuevasColumnas, BigComplex relleno) {
        if (nuevasFilas <= 0 || nuevasColumnas <= 0) throw new DimensionMatrizException("Dimensión inválida");
        BigComplex v = r(Objects.requireNonNull(relleno));
        BigComplex[][] d = nuevosDatos(nuevasFilas, nuevasColumnas, v);
        for (int i = 0; i < Math.min(filas(), nuevasFilas); i++)
            for (int j = 0; j < Math.min(columnas(), nuevasColumnas); j++) d[i][j] = get(i, j);
        return crear(d, mathContext, tolerancia);
    }

    public final M redimensionar(BigInteger nuevasFilas, BigInteger nuevasColumnas, BigComplex relleno) {
        return redimensionar(exactIntDimension(nuevasFilas, "nuevasFilas"),
                exactIntDimension(nuevasColumnas, "nuevasColumnas"), relleno);
    }

    public final M rellenar(BigComplex valor) {
        return crear(nuevosDatos(filas(), columnas(), r(Objects.requireNonNull(valor))), mathContext, tolerancia);
    }

    public final M map(UnaryOperator<BigComplex> funcion) {
        Objects.requireNonNull(funcion);
        BigComplex[][] d = new BigComplex[filas()][columnas()];
        for (int i = 0; i < filas(); i++)
            for (int j = 0; j < columnas(); j++) d[i][j] = r(Objects.requireNonNull(funcion.apply(get(i, j))));
        return crear(d, mathContext, tolerancia);
    }

    public final M zip(MatrizCompleja otra, BinaryOperator<BigComplex> funcion) {
        mismasDimensiones(otra);
        Objects.requireNonNull(funcion);
        BigComplex[][] d = new BigComplex[filas()][columnas()];
        for (int i = 0; i < filas(); i++)
            for (int j = 0; j < columnas(); j++)
                d[i][j] = r(Objects.requireNonNull(funcion.apply(get(i, j), otra.get(i, j))));
        return crear(d, mathContext, tolerancia);
    }

    private static BigComplex[][] nuevosDatos(int f, int c, BigComplex valor) {
        BigComplex[][] d = new BigComplex[f][c];
        for (BigComplex[] fila : d) Arrays.fill(fila, valor);
        return d;
    }

    public final M suma(MatrizCompleja otra) {
        return zip(otra, (a, b) -> a.add(b, mathContext));
    }

    public final M resta(MatrizCompleja otra) {
        return zip(otra, (a, b) -> a.subtract(b, mathContext));
    }

    public final M opuesta() { return map(BigComplex::negate); }

    public final M productoEscalar(BigComplex escalar) {
        Objects.requireNonNull(escalar);
        return map(x -> x.multiply(escalar, mathContext));
    }

    public final M productoEscalar(BigDecimal escalar) {
        return productoEscalar(BigComplex.valueOf(Objects.requireNonNull(escalar)));
    }

    public final M productoEscalar(BigInteger escalar) {
        return productoEscalar(new BigDecimal(Objects.requireNonNull(escalar, "El escalar no puede ser null")));
    }

    public final M productoEscalar(double escalar) {
        if (!Double.isFinite(escalar)) throw new IllegalArgumentException("El escalar debe ser finito");
        return productoEscalar(Complejos.de(escalar));
    }

    public final M dividirPorEscalar(BigComplex escalar) {
        Objects.requireNonNull(escalar);
        if (cero(escalar)) throw new DivisionPorCeroException("No se puede dividir por cero");
        return map(x -> x.divide(escalar, mathContext));
    }

    public final M dividirPorEscalar(BigDecimal escalar) {
        return dividirPorEscalar(BigComplex.valueOf(Objects.requireNonNull(escalar)));
    }

    public final M dividirPorEscalar(BigInteger escalar) {
        return dividirPorEscalar(new BigDecimal(Objects.requireNonNull(escalar, "El escalar no puede ser null")));
    }

    public final M dividirPorEscalar(double escalar) {
        if (!Double.isFinite(escalar)) throw new IllegalArgumentException("El escalar debe ser finito");
        return dividirPorEscalar(Complejos.de(escalar));
    }

    public final M combinacionLineal(BigComplex alfa, MatrizCompleja otra, BigComplex beta) {
        return productoEscalar(alfa).suma(comoEste(otra).productoEscalar(beta));
    }

    @SuppressWarnings("unchecked")
    private M comoEste(MatrizCompleja otra) {
        mismaPolitica(otra);
        if (getClass().isInstance(otra)) return (M) otra;
        BigComplex[][] d = new BigComplex[otra.filas()][otra.columnas()];
        for (int i = 0; i < otra.filas(); i++)
            for (int j = 0; j < otra.columnas(); j++) d[i][j] = otra.get(i, j);
        return crear(d, mathContext, tolerancia);
    }

    public final M producto(MatrizCompleja otra) {
        validarProductoCompatible(otra);
        BigComplex[][] d = nuevosDatos(filas(), otra.columnas(), ZERO);
        for (int i = 0; i < filas(); i++)
            for (int k = 0; k < columnas(); k++)
                for (int j = 0; j < otra.columnas(); j++)
                    d[i][j] = r(d[i][j].add(get(i, k).multiply(otra.get(k, j), mathContext), mathContext));
        return crear(d, mathContext, tolerancia);
    }

    /** Multiplica esta matriz por {@code otra} empleando el algoritmo indicado. */
    public final M producto(MatrizCompleja otra, AlgoritmoMultiplicacion algoritmo) {
        Objects.requireNonNull(algoritmo, "El algoritmo de multiplicación no puede ser null");
        return switch (algoritmo) {
            case CLASICO -> productoClasico(otra);
            case BLOQUES -> productoBloques(otra, 32);
            case DIVIDE_Y_VENCERAS -> productoDivideYVenceras(otra);
            case WINOGRAD -> productoWinograd(otra);
            case STRASSEN_POTENCIA_DE_2 -> productoStrassenPotenciaDe2(otra);
            case STRASSEN -> productoStrassen(otra);
            case STRASSEN_RELLENO -> productoStrassenConRelleno(otra);
            case STRASSEN_WINOGRAD -> productoStrassenWinograd(otra);
            case TRES_M -> producto3M(otra);
        };
    }

    /** Multiplicación clásica mediante triple bucle O(m·k·n). */
    public final M productoClasico(MatrizCompleja otra) {
        return producto(otra);
    }

    /** Multiplicación por bloques (tiling) con bloques de lado {@code tamanoBloque}. */
    public final M productoBloques(MatrizCompleja otra, int tamanoBloque) {
        validarProductoCompatible(otra);
        if (tamanoBloque <= 0) throw new IllegalArgumentException("El tamaño de bloque debe ser positivo");
        int n = otra.columnas();
        BigComplex[][] a = copiaDatos();
        BigComplex[][] b = copiarMatrizCompleja(otra);
        BigComplex[][] c = nuevosDatos(filas(), n, ZERO);
        for (int ii = 0; ii < filas(); ii += tamanoBloque) {
            int iFin = Math.min(ii + tamanoBloque, filas());
            for (int kk = 0; kk < columnas(); kk += tamanoBloque) {
                int kFin = Math.min(kk + tamanoBloque, columnas());
                for (int jj = 0; jj < n; jj += tamanoBloque) {
                    int jFin = Math.min(jj + tamanoBloque, n);
                    for (int i = ii; i < iFin; i++) {
                        for (int k = kk; k < kFin; k++) {
                            BigComplex aik = a[i][k];
                            for (int j = jj; j < jFin; j++) {
                                c[i][j] = r(c[i][j].add(aik.multiply(b[k][j], mathContext), mathContext));
                            }
                        }
                    }
                }
            }
        }
        return crear(c, mathContext, tolerancia);
    }

    /** Multiplicación recursiva divide y vencerás (cache-oblivious) para cualquier tamaño compatible. */
    public final M productoDivideYVenceras(MatrizCompleja otra) {
        return productoDivideYVenceras(otra, 1);
    }

    /** Multiplicación recursiva divide y vencerás con caso base clásico por debajo de {@code umbral}. */
    public final M productoDivideYVenceras(MatrizCompleja otra, int umbral) {
        validarProductoCompatible(otra);
        validarUmbralPositivo(umbral);
        BigComplex[][] a = copiaDatos();
        BigComplex[][] b = copiarMatrizCompleja(otra);
        BigComplex[][] c = nuevosDatos(filas(), otra.columnas(), ZERO);
        multiplicarDivideYVenceras(a, 0, 0, b, 0, 0, c, 0, 0, filas(), columnas(), otra.columnas(), umbral);
        return crear(c, mathContext, tolerancia);
    }

    /** Algoritmo de Winograd clásico que reduce a la mitad las multiplicaciones escalares. */
    public final M productoWinograd(MatrizCompleja otra) {
        validarProductoCompatible(otra);
        int m = filas();
        int k = columnas();
        int n = otra.columnas();
        int pares = k / 2;
        boolean impar = (k & 1) == 1;
        BigComplex[][] a = copiaDatos();
        BigComplex[][] b = copiarMatrizCompleja(otra);
        BigComplex[] factoresFila = new BigComplex[m];
        for (int i = 0; i < m; i++) {
            BigComplex suma = ZERO;
            for (int p = 0; p < pares; p++) {
                suma = r(suma.add(a[i][2 * p].multiply(a[i][2 * p + 1], mathContext), mathContext));
            }
            factoresFila[i] = suma;
        }
        BigComplex[] factoresColumna = new BigComplex[n];
        for (int j = 0; j < n; j++) {
            BigComplex suma = ZERO;
            for (int p = 0; p < pares; p++) {
                suma = r(suma.add(b[2 * p][j].multiply(b[2 * p + 1][j], mathContext), mathContext));
            }
            factoresColumna[j] = suma;
        }
        BigComplex[][] c = new BigComplex[m][n];
        for (int i = 0; i < m; i++) {
            for (int j = 0; j < n; j++) {
                BigComplex acum = r(factoresFila[i].negate().subtract(factoresColumna[j], mathContext));
                for (int p = 0; p < pares; p++) {
                    BigComplex s1 = r(a[i][2 * p].add(b[2 * p + 1][j], mathContext));
                    BigComplex s2 = r(a[i][2 * p + 1].add(b[2 * p][j], mathContext));
                    acum = r(acum.add(s1.multiply(s2, mathContext), mathContext));
                }
                if (impar) {
                    acum = r(acum.add(a[i][k - 1].multiply(b[k - 1][j], mathContext), mathContext));
                }
                c[i][j] = acum;
            }
        }
        return crear(c, mathContext, tolerancia);
    }

    /** Algoritmo de Strassen clásico estricto para matrices cuadradas de orden potencia de 2. */
    public final M productoStrassenPotenciaDe2(MatrizCompleja otra) {
        return productoStrassenPotenciaDe2(otra, 1);
    }

    /**
     * Algoritmo de Strassen clásico estricto para matrices cuadradas de orden potencia de 2,
     * conmutando a multiplicación clásica cuando el subproblema tiene orden menor o igual a {@code umbral}.
     */
    public final M productoStrassenPotenciaDe2(MatrizCompleja otra, int umbral) {
        mismaPolitica(otra);
        validarUmbralPositivo(umbral);
        if (!esCuadrada()) {
            throw new MatrizNoCuadradaException("Strassen clásico requiere matriz cuadrada, no " + filas() + "x" + columnas());
        }
        if (otra.filas() != otra.columnas()) {
            throw new MatrizNoCuadradaException("Strassen clásico requiere segunda matriz cuadrada, no "
                    + otra.filas() + "x" + otra.columnas());
        }
        if (filas() != otra.filas()) {
            throw new DimensionMatrizException("Strassen clásico requiere matrices cuadradas del mismo orden: "
                    + filas() + " y " + otra.filas());
        }
        if (!esPotenciaDe2(filas())) {
            throw new DimensionMatrizException("Strassen clásico requiere orden potencia de 2, no " + filas());
        }
        BigComplex[][] resultado = strassenCuadrado(copiaDatos(), copiarMatrizCompleja(otra), filas(), umbral);
        return crear(resultado, mathContext, tolerancia);
    }

    /**
     * Generalización de Strassen para matrices de cualquier tamaño compatible (cuadradas o
     * rectangulares, pares o impares) mediante partición par y peeling dinámico de bordes impares.
     */
    public final M productoStrassen(MatrizCompleja otra) {
        return productoStrassen(otra, 1);
    }

    /** Generalización de Strassen por peeling dinámico con umbral clásico configurable. */
    public final M productoStrassen(MatrizCompleja otra, int umbral) {
        validarProductoCompatible(otra);
        validarUmbralPositivo(umbral);
        BigComplex[][] resultado = strassenGeneral(copiaDatos(), copiarMatrizCompleja(otra), umbral, false);
        return crear(resultado, mathContext, tolerancia);
    }

    /**
     * Generalización de Strassen para cualquier tamaño compatible mediante relleno con ceros
     * hasta la siguiente potencia de 2 y recorte posterior al tamaño exacto.
     */
    public final M productoStrassenConRelleno(MatrizCompleja otra) {
        return productoStrassenConRelleno(otra, 1);
    }

    /** Generalización de Strassen mediante relleno con ceros a potencia de 2 y umbral configurable. */
    public final M productoStrassenConRelleno(MatrizCompleja otra, int umbral) {
        validarProductoCompatible(otra);
        validarUmbralPositivo(umbral);
        int maxDim = Math.max(filas(), Math.max(columnas(), otra.columnas()));
        int tam = siguientePotenciaDe2(maxDim);
        BigComplex[][] aPad = copiarConRelleno(this, tam);
        BigComplex[][] bPad = copiarConRelleno(otra, tam);
        BigComplex[][] cPad = strassenCuadrado(aPad, bPad, tam, umbral);
        return crear(subArreglo(cPad, 0, filas(), 0, otra.columnas()), mathContext, tolerancia);
    }

    /**
     * Variante Strassen-Winograd (7 productos y 15 sumas/restas por nivel en lugar de 18)
     * generalizada para matrices de cualquier tamaño compatible.
     */
    public final M productoStrassenWinograd(MatrizCompleja otra) {
        return productoStrassenWinograd(otra, 1);
    }

    /** Variante Strassen-Winograd generalizada con umbral clásico configurable. */
    public final M productoStrassenWinograd(MatrizCompleja otra, int umbral) {
        validarProductoCompatible(otra);
        validarUmbralPositivo(umbral);
        BigComplex[][] resultado = strassenGeneral(copiaDatos(), copiarMatrizCompleja(otra), umbral, true);
        return crear(resultado, mathContext, tolerancia);
    }

    /**
     * Multiplicación compleja 3M de Gauss: calcula (A_r + i·A_i)(B_r + i·B_i)
     * mediante 3 productos matriciales reales en lugar de 4.
     */
    public final M producto3M(MatrizCompleja otra) {
        validarProductoCompatible(otra);
        int m = filas(), k = columnas(), n = otra.columnas();
        BigDecimal[][] ar = new BigDecimal[m][k], ai = new BigDecimal[m][k], as = new BigDecimal[m][k];
        BigDecimal[][] br = new BigDecimal[k][n], bi = new BigDecimal[k][n], bs = new BigDecimal[k][n];
        for (int i = 0; i < m; i++) {
            for (int p = 0; p < k; p++) {
                BigComplex z = get(i, p);
                ar[i][p] = z.re;
                ai[i][p] = z.im;
                as[i][p] = z.re.add(z.im, mathContext);
            }
        }
        for (int p = 0; p < k; p++) {
            for (int j = 0; j < n; j++) {
                BigComplex z = otra.get(p, j);
                br[p][j] = z.re;
                bi[p][j] = z.im;
                bs[p][j] = z.re.add(z.im, mathContext);
            }
        }
        BigDecimal[][] p1 = multiplicarReales(ar, br);
        BigDecimal[][] p2 = multiplicarReales(ai, bi);
        BigDecimal[][] p3 = multiplicarReales(as, bs);
        BigComplex[][] c = new BigComplex[m][n];
        for (int i = 0; i < m; i++) {
            for (int j = 0; j < n; j++) {
                BigDecimal re = p1[i][j].subtract(p2[i][j], mathContext);
                BigDecimal im = p3[i][j].subtract(p1[i][j], mathContext).subtract(p2[i][j], mathContext);
                c[i][j] = r(BigComplex.valueOf(re, im));
            }
        }
        return crear(c, mathContext, tolerancia);
    }

    private BigDecimal[][] multiplicarReales(BigDecimal[][] a, BigDecimal[][] b) {
        int m = a.length, k = a[0].length, n = b[0].length;
        BigDecimal[][] c = new BigDecimal[m][n];
        for (int i = 0; i < m; i++) Arrays.fill(c[i], BigDecimal.ZERO);
        for (int i = 0; i < m; i++) {
            for (int p = 0; p < k; p++) {
                BigDecimal aip = a[i][p];
                if (aip.signum() == 0) continue;
                for (int j = 0; j < n; j++) {
                    c[i][j] = c[i][j].add(aip.multiply(b[p][j], mathContext), mathContext);
                }
            }
        }
        return c;
    }

    private void validarProductoCompatible(MatrizCompleja otra) {
        mismaPolitica(otra);
        if (columnas() != otra.filas()) {
            throw new DimensionMatrizException("Producto matricial incompatible");
        }
    }

    private static void validarUmbralPositivo(int umbral) {
        if (umbral <= 0) {
            throw new IllegalArgumentException("El umbral debe ser positivo");
        }
    }

    private static boolean esPotenciaDe2(int n) {
        return n > 0 && (n & (n - 1)) == 0;
    }

    private static int siguientePotenciaDe2(int n) {
        if (n <= 1) return 1;
        if (n > (1 << 30)) throw new DimensionMatrizException("Dimensión demasiado grande para relleno a potencia de 2");
        return Integer.highestOneBit(n - 1) << 1;
    }

    private static BigComplex[][] copiarMatrizCompleja(MatrizCompleja origen) {
        BigComplex[][] copia = new BigComplex[origen.filas()][origen.columnas()];
        for (int i = 0; i < origen.filas(); i++) {
            for (int j = 0; j < origen.columnas(); j++) {
                copia[i][j] = origen.get(i, j);
            }
        }
        return copia;
    }

    private static BigComplex[][] copiarConRelleno(MatrizCompleja origen, int tamano) {
        BigComplex[][] copia = nuevosDatos(tamano, tamano, ZERO);
        for (int i = 0; i < origen.filas(); i++) {
            for (int j = 0; j < origen.columnas(); j++) {
                copia[i][j] = origen.get(i, j);
            }
        }
        return copia;
    }

    private static BigComplex[][] subArreglo(BigComplex[][] origen, int filaInicio, int filaFin,
                                             int colInicio, int colFin) {
        int m = filaFin - filaInicio;
        int n = colFin - colInicio;
        BigComplex[][] sub = new BigComplex[m][n];
        for (int i = 0; i < m; i++) {
            System.arraycopy(origen[filaInicio + i], colInicio, sub[i], 0, n);
        }
        return sub;
    }

    private BigComplex[][] sumarArreglos(BigComplex[][] a, BigComplex[][] b) {
        int m = a.length;
        int n = a[0].length;
        BigComplex[][] c = new BigComplex[m][n];
        for (int i = 0; i < m; i++) {
            for (int j = 0; j < n; j++) {
                c[i][j] = r(a[i][j].add(b[i][j], mathContext));
            }
        }
        return c;
    }

    private BigComplex[][] restarArreglos(BigComplex[][] a, BigComplex[][] b) {
        int m = a.length;
        int n = a[0].length;
        BigComplex[][] c = new BigComplex[m][n];
        for (int i = 0; i < m; i++) {
            for (int j = 0; j < n; j++) {
                c[i][j] = r(a[i][j].subtract(b[i][j], mathContext));
            }
        }
        return c;
    }

    private BigComplex[][] multiplicarClasicoArreglo(BigComplex[][] a, BigComplex[][] b) {
        int m = a.length;
        int k = a[0].length;
        int n = b[0].length;
        BigComplex[][] c = nuevosDatos(m, n, ZERO);
        for (int i = 0; i < m; i++) {
            for (int p = 0; p < k; p++) {
                BigComplex aip = a[i][p];
                for (int j = 0; j < n; j++) {
                    c[i][j] = r(c[i][j].add(aip.multiply(b[p][j], mathContext), mathContext));
                }
            }
        }
        return c;
    }

    private void multiplicarDivideYVenceras(BigComplex[][] a, int ar, int ac,
                                            BigComplex[][] b, int br, int bc,
                                            BigComplex[][] c, int cr, int cc,
                                            int m, int k, int n, int umbral) {
        if (Math.max(m, Math.max(k, n)) <= umbral) {
            for (int i = 0; i < m; i++) {
                for (int p = 0; p < k; p++) {
                    BigComplex aip = a[ar + i][ac + p];
                    for (int j = 0; j < n; j++) {
                        c[cr + i][cc + j] = r(c[cr + i][cc + j].add(
                                aip.multiply(b[br + p][bc + j], mathContext), mathContext));
                    }
                }
            }
            return;
        }
        if (m >= k && m >= n) {
            int m1 = m / 2;
            multiplicarDivideYVenceras(a, ar, ac, b, br, bc, c, cr, cc, m1, k, n, umbral);
            multiplicarDivideYVenceras(a, ar + m1, ac, b, br, bc, c, cr + m1, cc, m - m1, k, n, umbral);
        } else if (n >= k) {
            int n1 = n / 2;
            multiplicarDivideYVenceras(a, ar, ac, b, br, bc, c, cr, cc, m, k, n1, umbral);
            multiplicarDivideYVenceras(a, ar, ac, b, br, bc + n1, c, cr, cc + n1, m, k, n - n1, umbral);
        } else {
            int k1 = k / 2;
            multiplicarDivideYVenceras(a, ar, ac, b, br, bc, c, cr, cc, m, k1, n, umbral);
            multiplicarDivideYVenceras(a, ar, ac + k1, b, br + k1, bc, c, cr, cc, m, k - k1, n, umbral);
        }
    }

    private BigComplex[][] strassenCuadrado(BigComplex[][] a, BigComplex[][] b, int n, int umbral) {
        if (n <= umbral || n == 1) {
            return multiplicarClasicoArreglo(a, b);
        }
        int mitad = n / 2;
        BigComplex[][] a11 = subArreglo(a, 0, mitad, 0, mitad);
        BigComplex[][] a12 = subArreglo(a, 0, mitad, mitad, n);
        BigComplex[][] a21 = subArreglo(a, mitad, n, 0, mitad);
        BigComplex[][] a22 = subArreglo(a, mitad, n, mitad, n);
        BigComplex[][] b11 = subArreglo(b, 0, mitad, 0, mitad);
        BigComplex[][] b12 = subArreglo(b, 0, mitad, mitad, n);
        BigComplex[][] b21 = subArreglo(b, mitad, n, 0, mitad);
        BigComplex[][] b22 = subArreglo(b, mitad, n, mitad, n);

        BigComplex[][] m1 = strassenCuadrado(sumarArreglos(a11, a22), sumarArreglos(b11, b22), mitad, umbral);
        BigComplex[][] m2 = strassenCuadrado(sumarArreglos(a21, a22), b11, mitad, umbral);
        BigComplex[][] m3 = strassenCuadrado(a11, restarArreglos(b12, b22), mitad, umbral);
        BigComplex[][] m4 = strassenCuadrado(a22, restarArreglos(b21, b11), mitad, umbral);
        BigComplex[][] m5 = strassenCuadrado(sumarArreglos(a11, a12), b22, mitad, umbral);
        BigComplex[][] m6 = strassenCuadrado(restarArreglos(a21, a11), sumarArreglos(b11, b12), mitad, umbral);
        BigComplex[][] m7 = strassenCuadrado(restarArreglos(a12, a22), sumarArreglos(b21, b22), mitad, umbral);

        BigComplex[][] c11 = sumarArreglos(restarArreglos(sumarArreglos(m1, m4), m5), m7);
        BigComplex[][] c12 = sumarArreglos(m3, m5);
        BigComplex[][] c21 = sumarArreglos(m2, m4);
        BigComplex[][] c22 = sumarArreglos(sumarArreglos(restarArreglos(m1, m2), m3), m6);
        return ensamblarCuadrantes(c11, c12, c21, c22, n, n);
    }

    private BigComplex[][] strassenGeneral(BigComplex[][] a, BigComplex[][] b, int umbral, boolean usarWinograd) {
        int m = a.length;
        int k = a[0].length;
        int n = b[0].length;
        if (m <= umbral || k <= umbral || n <= umbral || m == 1 || k == 1 || n == 1) {
            return multiplicarClasicoArreglo(a, b);
        }
        int mitadM = m / 2;
        int mitadK = k / 2;
        int mitadN = n / 2;
        int mPar = 2 * mitadM;
        int kPar = 2 * mitadK;
        int nPar = 2 * mitadN;

        BigComplex[][] a11 = subArreglo(a, 0, mitadM, 0, mitadK);
        BigComplex[][] a12 = subArreglo(a, 0, mitadM, mitadK, kPar);
        BigComplex[][] a21 = subArreglo(a, mitadM, mPar, 0, mitadK);
        BigComplex[][] a22 = subArreglo(a, mitadM, mPar, mitadK, kPar);
        BigComplex[][] b11 = subArreglo(b, 0, mitadK, 0, mitadN);
        BigComplex[][] b12 = subArreglo(b, 0, mitadK, mitadN, nPar);
        BigComplex[][] b21 = subArreglo(b, mitadK, kPar, 0, mitadN);
        BigComplex[][] b22 = subArreglo(b, mitadK, kPar, mitadN, nPar);

        BigComplex[][] c11;
        BigComplex[][] c12;
        BigComplex[][] c21;
        BigComplex[][] c22;
        if (usarWinograd) {
            BigComplex[][] s1 = sumarArreglos(a21, a22);
            BigComplex[][] s2 = restarArreglos(s1, a11);
            BigComplex[][] s3 = restarArreglos(a11, a21);
            BigComplex[][] s4 = restarArreglos(a12, s2);
            BigComplex[][] t1 = restarArreglos(b12, b11);
            BigComplex[][] t2 = restarArreglos(b22, t1);
            BigComplex[][] t3 = restarArreglos(b22, b12);
            BigComplex[][] t4 = restarArreglos(t2, b21);

            BigComplex[][] p1 = strassenGeneral(a11, b11, umbral, true);
            BigComplex[][] p2 = strassenGeneral(a12, b21, umbral, true);
            BigComplex[][] p3 = strassenGeneral(s4, b22, umbral, true);
            BigComplex[][] p4 = strassenGeneral(a22, t4, umbral, true);
            BigComplex[][] p5 = strassenGeneral(s1, t1, umbral, true);
            BigComplex[][] p6 = strassenGeneral(s2, t2, umbral, true);
            BigComplex[][] p7 = strassenGeneral(s3, t3, umbral, true);

            BigComplex[][] u1 = sumarArreglos(p1, p2);
            BigComplex[][] u2 = sumarArreglos(p1, p6);
            BigComplex[][] u3 = sumarArreglos(u2, p7);
            BigComplex[][] u4 = sumarArreglos(u2, p5);
            BigComplex[][] u5 = sumarArreglos(u4, p3);
            BigComplex[][] u6 = restarArreglos(u3, p4);
            BigComplex[][] u7 = sumarArreglos(u3, p5);

            c11 = u1;
            c12 = u5;
            c21 = u6;
            c22 = u7;
        } else {
            BigComplex[][] m1 = strassenGeneral(sumarArreglos(a11, a22), sumarArreglos(b11, b22), umbral, false);
            BigComplex[][] m2 = strassenGeneral(sumarArreglos(a21, a22), b11, umbral, false);
            BigComplex[][] m3 = strassenGeneral(a11, restarArreglos(b12, b22), umbral, false);
            BigComplex[][] m4 = strassenGeneral(a22, restarArreglos(b21, b11), umbral, false);
            BigComplex[][] m5 = strassenGeneral(sumarArreglos(a11, a12), b22, umbral, false);
            BigComplex[][] m6 = strassenGeneral(restarArreglos(a21, a11), sumarArreglos(b11, b12), umbral, false);
            BigComplex[][] m7 = strassenGeneral(restarArreglos(a12, a22), sumarArreglos(b21, b22), umbral, false);

            c11 = sumarArreglos(restarArreglos(sumarArreglos(m1, m4), m5), m7);
            c12 = sumarArreglos(m3, m5);
            c21 = sumarArreglos(m2, m4);
            c22 = sumarArreglos(sumarArreglos(restarArreglos(m1, m2), m3), m6);
        }

        BigComplex[][] c = ensamblarCuadrantes(c11, c12, c21, c22, m, n);
        if (k > kPar) {
            int kUltimo = k - 1;
            for (int i = 0; i < mPar; i++) {
                BigComplex aik = a[i][kUltimo];
                for (int j = 0; j < nPar; j++) {
                    c[i][j] = r(c[i][j].add(aik.multiply(b[kUltimo][j], mathContext), mathContext));
                }
            }
        }
        if (m > mPar) {
            int iUltima = m - 1;
            for (int j = 0; j < n; j++) {
                BigComplex suma = ZERO;
                for (int p = 0; p < k; p++) {
                    suma = r(suma.add(a[iUltima][p].multiply(b[p][j], mathContext), mathContext));
                }
                c[iUltima][j] = suma;
            }
        }
        if (n > nPar) {
            int jUltima = n - 1;
            for (int i = 0; i < mPar; i++) {
                BigComplex suma = ZERO;
                for (int p = 0; p < k; p++) {
                    suma = r(suma.add(a[i][p].multiply(b[p][jUltima], mathContext), mathContext));
                }
                c[i][jUltima] = suma;
            }
        }
        return c;
    }

    private static BigComplex[][] ensamblarCuadrantes(BigComplex[][] c11, BigComplex[][] c12,
                                                      BigComplex[][] c21, BigComplex[][] c22,
                                                      int filasTotal, int columnasTotal) {
        int m2 = c11.length;
        int n2 = c11[0].length;
        BigComplex[][] c = nuevosDatos(filasTotal, columnasTotal, ZERO);
        for (int i = 0; i < m2; i++) {
            System.arraycopy(c11[i], 0, c[i], 0, n2);
            System.arraycopy(c12[i], 0, c[i], n2, n2);
            System.arraycopy(c21[i], 0, c[m2 + i], 0, n2);
            System.arraycopy(c22[i], 0, c[m2 + i], n2, n2);
        }
        return c;
    }

    public final BigComplex[] productoPorVectorColumna(BigComplex[] vector) {
        Objects.requireNonNull(vector);
        if (vector.length != columnas()) throw new DimensionMatrizException("Vector incompatible");
        BigComplex[] salida = new BigComplex[filas()];
        for (int i = 0; i < filas(); i++) {
            BigComplex suma = ZERO;
            for (int j = 0; j < columnas(); j++)
                suma = suma.add(get(i, j).multiply(Objects.requireNonNull(vector[j]), mathContext), mathContext);
            salida[i] = r(suma);
        }
        return salida;
    }

    public final BigComplex[] vectorFilaPorMatriz(BigComplex[] vector) {
        Objects.requireNonNull(vector);
        if (vector.length != filas()) throw new DimensionMatrizException("Vector incompatible");
        BigComplex[] salida = new BigComplex[columnas()];
        for (int j = 0; j < columnas(); j++) {
            BigComplex suma = ZERO;
            for (int i = 0; i < filas(); i++)
                suma = suma.add(Objects.requireNonNull(vector[i]).multiply(get(i, j), mathContext), mathContext);
            salida[j] = r(suma);
        }
        return salida;
    }

    public final M potencia(int exponente) { return potenciaRapida(BigInteger.valueOf(exponente)); }

    public final M potencia(BigInteger exponente) { return potenciaRapida(exponente); }

    public final M potenciaRapida(int exponente) { return potenciaRapida(BigInteger.valueOf(exponente)); }

    /** Exponenciación binaria matricial para exponentes enteros de precisión arbitraria. */
    public final M potenciaRapida(BigInteger exponente) {
        exigirCuadrada();
        Objects.requireNonNull(exponente, "El exponente no puede ser null");
        if (exponente.signum() < 0) return potenciaNegativa(exponente);
        M resultado = identidadInterna(filas());
        M base = comoEste(this);
        BigInteger e = exponente;
        while (e.signum() > 0) {
            if (e.testBit(0)) resultado = resultado.producto(base);
            e = e.shiftRight(1);
            if (e.signum() > 0) base = base.producto(base);
        }
        return resultado;
    }

    public final M potenciaNegativa(int exponente) { return potenciaNegativa(BigInteger.valueOf(exponente)); }

    public final M potenciaNegativa(BigInteger exponente) {
        exigirCuadrada();
        Objects.requireNonNull(exponente, "El exponente no puede ser null");
        if (exponente.signum() >= 0) throw new IllegalArgumentException("El exponente debe ser negativo");
        return inversa().potenciaRapida(exponente.negate());
    }

    public final M productoHadamard(MatrizCompleja otra) {
        return zip(otra, (a, b) -> a.multiply(b, mathContext));
    }

    public final M cocienteHadamard(MatrizCompleja otra) {
        return zip(otra, (a, b) -> {
            if (cero(b)) throw new DivisionPorCeroException("Cero en el divisor de Hadamard");
            return a.divide(b, mathContext);
        });
    }

    public final M productoKronecker(MatrizCompleja otra) {
        mismaPolitica(otra);
        BigComplex[][] d = new BigComplex[filas() * otra.filas()][columnas() * otra.columnas()];
        for (int i = 0; i < filas(); i++)
            for (int j = 0; j < columnas(); j++)
                for (int k = 0; k < otra.filas(); k++)
                    for (int l = 0; l < otra.columnas(); l++)
                        d[i * otra.filas() + k][j * otra.columnas() + l] =
                                r(get(i, j).multiply(otra.get(k, l), mathContext));
        return crear(d, mathContext, tolerancia);
    }

    public final M productoKhatriRao(MatrizCompleja otra) {
        mismaPolitica(otra);
        if (columnas() != otra.columnas()) throw new DimensionMatrizException("Khatri-Rao exige igual número de columnas");
        BigComplex[][] d = new BigComplex[filas() * otra.filas()][columnas()];
        for (int j = 0; j < columnas(); j++)
            for (int i = 0; i < filas(); i++)
                for (int k = 0; k < otra.filas(); k++)
                    d[i * otra.filas() + k][j] = r(get(i, j).multiply(otra.get(k, j), mathContext));
        return crear(d, mathContext, tolerancia);
    }

    public final M productoExterior(BigComplex[] x, BigComplex[] y) {
        Objects.requireNonNull(x, "El vector x no puede ser null");
        Objects.requireNonNull(y, "El vector y no puede ser null");
        if (x.length == 0 || y.length == 0) throw new DimensionMatrizException("Los vectores exteriores no pueden estar vacíos");
        BigComplex[][] d = new BigComplex[x.length][y.length];
        for (int i = 0; i < x.length; i++)
            for (int j = 0; j < y.length; j++)
                d[i][j] = r(Objects.requireNonNull(x[i]).multiply(Objects.requireNonNull(y[j]).conjugate(), mathContext));
        return crear(d, mathContext, tolerancia);
    }

    public final BigComplex productoInterior(BigComplex[] x, BigComplex[] y) {
        if (x == null || y == null || x.length != y.length) throw new DimensionMatrizException("Vectores incompatibles");
        BigComplex s = ZERO;
        for (int i = 0; i < x.length; i++)
            s = s.add(Objects.requireNonNull(x[i]).conjugate().multiply(Objects.requireNonNull(y[i]), mathContext), mathContext);
        return r(s);
    }

    public final BigComplex productoFrobenius(MatrizCompleja otra) {
        mismasDimensiones(otra);
        BigComplex s = ZERO;
        for (int i = 0; i < filas(); i++)
            for (int j = 0; j < columnas(); j++)
                s = s.add(get(i, j).conjugate().multiply(otra.get(i, j), mathContext), mathContext);
        return r(s);
    }

    public final BigComplex productoInternoFrobenius(MatrizCompleja otra) { return productoFrobenius(otra); }
    public final M conmutador(MatrizCompleja otra) {
        exigirCuadrada();
        mismasDimensiones(otra);
        return producto(otra).resta(comoEste(otra).producto(this));
    }
    public final M anticonmutador(MatrizCompleja otra) {
        exigirCuadrada();
        mismasDimensiones(otra);
        return producto(otra).suma(comoEste(otra).producto(this));
    }

    public final BigComplex formaBilineal(BigComplex[] x, BigComplex[] y) {
        Objects.requireNonNull(x, "El vector x no puede ser null");
        if (x.length != filas()) throw new DimensionMatrizException("Vector izquierdo incompatible");
        return productoInteriorSinConjugar(x, productoPorVectorColumna(y));
    }

    public final BigComplex formaSesquilineal(BigComplex[] x, BigComplex[] y) {
        Objects.requireNonNull(x, "El vector x no puede ser null");
        if (x.length != filas()) throw new DimensionMatrizException("Vector izquierdo incompatible");
        return productoInterior(x, productoPorVectorColumna(y));
    }

    public final BigComplex formaCuadratica(BigComplex[] x) {
        exigirCuadrada();
        return formaSesquilineal(x, x);
    }
    public final BigComplex quadraticForm(BigComplex[] x) { return formaCuadratica(x); }

    public final BigComplex sandwich(BigComplex[] x, BigComplex[] y) {
        return formaSesquilineal(x, y);
    }

    private BigComplex productoInteriorSinConjugar(BigComplex[] x, BigComplex[] y) {
        if (x == null || y == null || x.length != y.length) throw new DimensionMatrizException("Vectores incompatibles");
        BigComplex s = ZERO;
        for (int i = 0; i < x.length; i++)
            s = s.add(Objects.requireNonNull(x[i]).multiply(Objects.requireNonNull(y[i]), mathContext), mathContext);
        return r(s);
    }

    public final M traspuesta() {
        BigComplex[][] d = new BigComplex[columnas()][filas()];
        for (int i = 0; i < filas(); i++) for (int j = 0; j < columnas(); j++) d[j][i] = get(i, j);
        return crear(d, mathContext, tolerancia);
    }

    public final M conjugada() { return map(BigComplex::conjugate); }
    public final M adjuntaHermitica() { return conjugada().traspuesta(); }
    public final M transpuestaConjugada() { return adjuntaHermitica(); }
    public final M parteReal() { return map(z -> BigComplex.valueOf(z.re)); }
    public final M parteImaginaria() { return map(z -> BigComplex.valueOf(z.im)); }
    public final M parteSimetrica() { exigirCuadrada(); return suma(traspuesta()).dividirPorEscalar(BigDecimal.TWO); }
    public final M parteAntisimetrica() { exigirCuadrada(); return resta(traspuesta()).dividirPorEscalar(BigDecimal.TWO); }
    public final M parteHermitica() { exigirCuadrada(); return suma(adjuntaHermitica()).dividirPorEscalar(BigDecimal.TWO); }
    public final M parteAntihermitica() { exigirCuadrada(); return resta(adjuntaHermitica()).dividirPorEscalar(BigDecimal.TWO); }

    public final BigComplex[] diagonalPrincipal() { return diagonales(0); }

    public final BigComplex[] diagonales(int desplazamiento) {
        if (desplazamiento <= -filas() || desplazamiento >= columnas())
            throw new IndiceMatrizException("Diagonal inexistente");
        int i0 = Math.max(0, -desplazamiento), j0 = Math.max(0, desplazamiento);
        int n = Math.min(filas() - i0, columnas() - j0);
        BigComplex[] d = new BigComplex[n];
        for (int k = 0; k < n; k++) d[k] = get(i0 + k, j0 + k);
        return d;
    }

    public final M triangularSuperior() {
        return mapPosicional((i, j, z) -> i <= j ? z : ZERO);
    }

    public final M triangularInferior() {
        return mapPosicional((i, j, z) -> i >= j ? z : ZERO);
    }

    public final M estrictamenteTriangularSuperior() {
        return mapPosicional((i, j, z) -> i < j ? z : ZERO);
    }

    public final M estrictamenteTriangularInferior() {
        return mapPosicional((i, j, z) -> i > j ? z : ZERO);
    }

    @FunctionalInterface
    protected interface OperacionPosicional {
        BigComplex aplicar(int fila, int columna, BigComplex valor);
    }

    protected final M mapPosicional(OperacionPosicional op) {
        BigComplex[][] d = new BigComplex[filas()][columnas()];
        for (int i = 0; i < filas(); i++)
            for (int j = 0; j < columnas(); j++) d[i][j] = op.aplicar(i, j, get(i, j));
        return crear(d, mathContext, tolerancia);
    }

    protected final M identidadInterna(int n) {
        BigComplex[][] d = nuevosDatos(n, n, ZERO);
        for (int i = 0; i < n; i++) d[i][i] = ONE;
        return crear(d, mathContext, tolerancia);
    }

    public final boolean esNula() {
        for (int i = 0; i < filas(); i++) for (int j = 0; j < columnas(); j++) if (!cero(get(i, j))) return false;
        return true;
    }

    public final boolean esIdentidad() { return esCuadrada() && esIdentidadRectangular(); }

    public final boolean esIdentidadRectangular() {
        for (int i = 0; i < filas(); i++)
            for (int j = 0; j < columnas(); j++) {
                BigComplex esperado = i == j ? ONE : ZERO;
                if (!Complejos.aproximadamenteIguales(get(i, j), esperado, tolerancia, mathContext)) return false;
            }
        return true;
    }

    public final boolean esDiagonal() {
        for (int i = 0; i < filas(); i++)
            for (int j = 0; j < columnas(); j++) if (i != j && !cero(get(i, j))) return false;
        return true;
    }

    public final boolean esEscalar() {
        if (!esCuadrada() || !esDiagonal()) return false;
        for (int i = 1; i < filas(); i++)
            if (!Complejos.aproximadamenteIguales(get(0, 0), get(i, i), tolerancia, mathContext)) return false;
        return true;
    }

    public final boolean esTriangularSuperior() {
        for (int i = 1; i < filas(); i++) for (int j = 0; j < Math.min(i, columnas()); j++) if (!cero(get(i, j))) return false;
        return true;
    }

    public final boolean esTriangularInferior() {
        for (int i = 0; i < filas(); i++) for (int j = i + 1; j < columnas(); j++) if (!cero(get(i, j))) return false;
        return true;
    }

    public final boolean esEstrictamenteTriangularSuperior() {
        return esTriangularSuperior() && diagonalCero();
    }

    public final boolean esEstrictamenteTriangularInferior() {
        return esTriangularInferior() && diagonalCero();
    }

    private boolean diagonalCero() {
        for (int i = 0; i < Math.min(filas(), columnas()); i++) if (!cero(get(i, i))) return false;
        return true;
    }

    public final boolean esBidiagonalSuperior() {
        return soloBandas(Set.of(0, 1));
    }

    public final boolean esBidiagonalInferior() {
        return soloBandas(Set.of(0, -1));
    }

    public final boolean esTridiagonal() {
        return soloBandas(Set.of(-1, 0, 1));
    }

    private boolean soloBandas(Set<Integer> bandas) {
        for (int i = 0; i < filas(); i++)
            for (int j = 0; j < columnas(); j++) if (!bandas.contains(j - i) && !cero(get(i, j))) return false;
        return true;
    }

    public final boolean esMatrizBanda() {
        return anchoDeBandaSuperior() + anchoDeBandaInferior() + 1 < Math.max(filas(), columnas());
    }

    public final int anchoDeBandaSuperior() {
        int ancho = 0;
        for (int i = 0; i < filas(); i++) for (int j = i; j < columnas(); j++) if (!cero(get(i, j))) ancho = Math.max(ancho, j - i);
        return ancho;
    }

    public final int anchoDeBandaInferior() {
        int ancho = 0;
        for (int i = 0; i < filas(); i++) for (int j = 0; j <= Math.min(i, columnas() - 1); j++)
            if (!cero(get(i, j))) ancho = Math.max(ancho, i - j);
        return ancho;
    }

    public final boolean esHessenbergSuperior() { return anchoDeBandaInferior() <= 1; }
    public final boolean esHessenbergInferior() { return anchoDeBandaSuperior() <= 1; }

    public final boolean esToeplitz() {
        for (int i = 1; i < filas(); i++) for (int j = 1; j < columnas(); j++)
            if (!Complejos.aproximadamenteIguales(get(i, j), get(i - 1, j - 1), tolerancia, mathContext)) return false;
        return true;
    }

    public final boolean esHankel() {
        for (int i = 1; i < filas(); i++) for (int j = 0; j + 1 < columnas(); j++)
            if (!Complejos.aproximadamenteIguales(get(i, j), get(i - 1, j + 1), tolerancia, mathContext)) return false;
        return true;
    }

    public final boolean esCirculante() {
        if (!esCuadrada()) return false;
        for (int i = 1; i < filas(); i++) for (int j = 0; j < columnas(); j++)
            if (!Complejos.aproximadamenteIguales(get(i, j), get(i - 1, (j - 1 + columnas()) % columnas()),
                    tolerancia, mathContext)) return false;
        return true;
    }

    public final boolean esMatrizDePermutacion() {
        if (!esCuadrada()) return false;
        for (int i = 0; i < filas(); i++) {
            int unos = 0;
            for (int j = 0; j < columnas(); j++) {
                if (Complejos.aproximadamenteIguales(get(i, j), ONE, tolerancia, mathContext)) unos++;
                else if (!cero(get(i, j))) return false;
            }
            if (unos != 1) return false;
        }
        for (int j = 0; j < columnas(); j++) {
            int unos = 0;
            for (int i = 0; i < filas(); i++) if (Complejos.aproximadamenteIguales(get(i, j), ONE, tolerancia, mathContext)) unos++;
            if (unos != 1) return false;
        }
        return true;
    }

    public final boolean esMonomial() {
        if (!esCuadrada()) return false;
        for (int i = 0; i < filas(); i++) {
            int nz = 0;
            for (int j = 0; j < columnas(); j++) if (!cero(get(i, j))) nz++;
            if (nz != 1) return false;
        }
        for (int j = 0; j < columnas(); j++) {
            int nz = 0;
            for (int i = 0; i < filas(); i++) if (!cero(get(i, j))) nz++;
            if (nz != 1) return false;
        }
        return true;
    }

    public final boolean esMatrizPorBloques(int[] cortesFilas, int[] cortesColumnas) {
        validarParticion(cortesFilas, filas());
        validarParticion(cortesColumnas, columnas());
        return true;
    }

    public final boolean esDiagonalPorBloques(int[] tamanos) {
        if (!esCuadrada()) return false;
        validarTamanosBloques(tamanos, filas());
        int inicioI = 0;
        for (int bi = 0; bi < tamanos.length; bi++) {
            int inicioJ = 0;
            for (int bj = 0; bj < tamanos.length; bj++) {
                if (bi != bj) {
                    for (int i = inicioI; i < inicioI + tamanos[bi]; i++)
                        for (int j = inicioJ; j < inicioJ + tamanos[bj]; j++) if (!cero(get(i, j))) return false;
                }
                inicioJ += tamanos[bj];
            }
            inicioI += tamanos[bi];
        }
        return true;
    }

    public final BigDecimal densidad() {
        int nz = 0;
        for (int i = 0; i < filas(); i++) for (int j = 0; j < columnas(); j++) if (!cero(get(i, j))) nz++;
        return BigDecimal.valueOf(nz).divide(BigDecimal.valueOf((long) filas() * columnas()), mathContext);
    }

    public final boolean esDispersa() { return densidad().compareTo(new BigDecimal("0.2")) <= 0; }

    public final boolean esBinaria() {
        for (int i = 0; i < filas(); i++) for (int j = 0; j < columnas(); j++)
            if (!cero(get(i, j)) && !Complejos.aproximadamenteIguales(get(i, j), ONE, tolerancia, mathContext)) return false;
        return true;
    }

    public final boolean esMatrizDeSignos() {
        for (int i = 0; i < filas(); i++) for (int j = 0; j < columnas(); j++) {
            BigComplex z = get(i, j);
            if (!z.isReal() || (z.re.compareTo(BigDecimal.ONE) != 0 && z.re.compareTo(BigDecimal.ONE.negate()) != 0)) return false;
        }
        return true;
    }

    public final boolean esNoNegativa() {
        for (int i = 0; i < filas(); i++) for (int j = 0; j < columnas(); j++)
            if (!cero(BigComplex.valueOf(get(i, j).im)) || get(i, j).re.compareTo(tolerancia.negate()) < 0) return false;
        return true;
    }

    public final boolean esPositivaPorEntradas() {
        for (int i = 0; i < filas(); i++) for (int j = 0; j < columnas(); j++)
            if (!cero(BigComplex.valueOf(get(i, j).im)) || get(i, j).re.compareTo(tolerancia) <= 0) return false;
        return true;
    }

    public final boolean esEstocasticaPorFilas() {
        if (!esNoNegativa()) return false;
        for (int i = 0; i < filas(); i++) {
            BigComplex s = ZERO;
            for (int j = 0; j < columnas(); j++) s = s.add(get(i, j), mathContext);
            if (!Complejos.aproximadamenteIguales(s, ONE, tolerancia, mathContext)) return false;
        }
        return true;
    }

    public final boolean esEstocasticaPorColumnas() {
        return traspuesta().esEstocasticaPorFilas();
    }

    public final boolean esDoblementeEstocastica() { return esEstocasticaPorFilas() && esEstocasticaPorColumnas(); }
    public final boolean esMatrizDeTransicion() { return esCuadrada() && esEstocasticaPorFilas(); }
    public final boolean esMatrizTransicion() { return esMatrizDeTransicion(); }

    public final boolean esSimetrica() { return esCuadrada() && aproximadamenteIgual(traspuesta(), tolerancia); }
    public final boolean esAntisimetrica() { return esCuadrada() && aproximadamenteIgual(traspuesta().opuesta(), tolerancia); }
    public final boolean esHermitica() { return esCuadrada() && aproximadamenteIgual(adjuntaHermitica(), tolerancia); }
    public final boolean esAntihermitica() { return esCuadrada() && aproximadamenteIgual(adjuntaHermitica().opuesta(), tolerancia); }
    public final boolean esOrtogonal() { return esCuadrada() && traspuesta().producto(this).esIdentidad(); }
    public final boolean esUnitaria() { return esCuadrada() && adjuntaHermitica().producto(this).esIdentidad(); }
    public final boolean esNormal() { return esCuadrada() && conmutaCon(adjuntaHermitica()); }
    public final boolean esIdempotente() { return esCuadrada() && potencia(2).aproximadamenteIgual(this, tolerancia); }
    public final boolean esInvolutiva() { return esCuadrada() && potencia(2).esIdentidad(); }

    public final boolean esNilpotente() {
        if (!esCuadrada()) return false;
        M p = comoEste(this);
        for (int k = 1; k <= filas(); k++) {
            if (p.esNula()) return true;
            p = p.producto(this);
        }
        return false;
    }

    public final int indiceDeNilpotencia() {
        if (!esCuadrada()) throw new MatrizNoCuadradaException("Nilpotencia exige matriz cuadrada");
        M p = comoEste(this);
        for (int k = 1; k <= filas(); k++) {
            if (p.esNula()) return k;
            p = p.producto(this);
        }
        throw new OperacionNoDefinidaException("La matriz no es nilpotente");
    }

    public final boolean esPeriodica() {
        if (!esCuadrada()) return false;
        M p = comoEste(this);
        for (int k = 1; k <= 2 * filas() * filas() + 1; k++) {
            if (k > 1 && p.aproximadamenteIgual(this, tolerancia)) return true;
            p = p.producto(this);
        }
        return false;
    }

    public final int periodo() {
        exigirCuadrada();
        M p = comoEste(this);
        for (int k = 1; k <= 2 * filas() * filas() + 1; k++) {
            if (k > 1 && p.aproximadamenteIgual(this, tolerancia)) return k - 1;
            p = p.producto(this);
        }
        throw new OperacionNoDefinidaException("No se detectó periodicidad en la cota finita");
    }

    public final boolean esSingular() { return esCuadrada() && cero(determinante()); }
    public final boolean esRegular() { return esCuadrada() && !esSingular(); }
    public final boolean esInvertible() { return esRegular(); }
    public final boolean tieneRangoCompleto() { return rango() == Math.min(filas(), columnas()); }
    public final boolean tieneRangoCompletoPorFilas() { return rango() == filas(); }
    public final boolean tieneRangoCompletoPorColumnas() { return rango() == columnas(); }
    public final boolean esProyector() { return esIdempotente(); }
    public final boolean esProyectorOrtogonal() { return esProyector() && esHermitica(); }
    public final boolean esProyectorOblicuo() { return esProyector() && !esHermitica(); }

    public final boolean esRotacion() {
        return esCuadrada() && todosReales() && esOrtogonal()
                && Complejos.aproximadamenteIguales(determinante(), ONE, tolerancia, mathContext);
    }

    public final boolean esReflexion() {
        return esCuadrada() && todosReales() && esOrtogonal()
                && Complejos.aproximadamenteIguales(determinante(), Complejos.MINUS_ONE, tolerancia, mathContext);
    }

    /** Una matriz cuadrada es reducible si su grafo dirigido asociado no es fuertemente conexo. */
    public final boolean esReducible() {
        if (!esCuadrada()) return false;
        if (filas() == 1) return false;
        return componentesFuertementeConexas().size() > 1;
    }

    public final boolean esIrreducible() { return esCuadrada() && !esReducible(); }

    /** Componentes fuertemente conexas del grafo dirigido de entradas no nulas (Kosaraju). */
    public final List<List<Integer>> componentesFuertementeConexas() {
        exigirCuadrada();
        int n = filas();
        boolean[] visitado = new boolean[n];
        List<Integer> orden = new ArrayList<>(n);
        for (int i = 0; i < n; i++) if (!visitado[i]) dfsPostOrden(i, visitado, orden);
        Arrays.fill(visitado, false);
        List<List<Integer>> sccs = new ArrayList<>();
        for (int idx = orden.size() - 1; idx >= 0; idx--) {
            int nodo = orden.get(idx);
            if (!visitado[nodo]) {
                List<Integer> comp = new ArrayList<>();
                dfsTranspuesto(nodo, visitado, comp);
                sccs.add(List.copyOf(comp));
            }
        }
        return List.copyOf(sccs);
    }

    private void dfsPostOrden(int u, boolean[] visitado, List<Integer> orden) {
        visitado[u] = true;
        for (int v = 0; v < filas(); v++) {
            if (!visitado[v] && !cero(get(u, v))) dfsPostOrden(v, visitado, orden);
        }
        orden.add(u);
    }

    private void dfsTranspuesto(int u, boolean[] visitado, List<Integer> comp) {
        visitado[u] = true;
        comp.add(u);
        for (int v = 0; v < filas(); v++) {
            if (!visitado[v] && !cero(get(v, u))) dfsTranspuesto(v, visitado, comp);
        }
    }

    public final boolean conmutaCon(MatrizCompleja otra) {
        mismaPolitica(otra);
        if (!esCuadrada() || filas() != otra.filas() || otra.filas() != otra.columnas()) return false;
        return producto(otra).aproximadamenteIgual(comoEste(otra).producto(this), tolerancia);
    }

    public final boolean esSemejanteA(MatrizCompleja otra) {
        mismaPolitica(otra);
        if (!esCuadrada() || filas() != otra.filas() || otra.filas() != otra.columnas()) return false;
        M b = comoEste(otra);
        if (!Complejos.aproximadamenteIguales(traza(), b.traza(), tolerancia, mathContext)
                || !Complejos.aproximadamenteIguales(determinante(), b.determinante(), tolerancia, mathContext)
                || rango() != b.rango()) return false;
        BigComplex[] pA = coeficientesPolinomioCaracteristico();
        BigComplex[] pB = b.coeficientesPolinomioCaracteristico();
        BigDecimal tolPol = tolerancia.multiply(BigDecimal.valueOf(100), mathContext);
        for (int i = 0; i < pA.length; i++) {
            if (!Complejos.aproximadamenteIguales(pA[i], pB[i], tolPol, mathContext)) return false;
        }
        BigComplex[] mA = polinomioMinimo();
        BigComplex[] mB = b.polinomioMinimo();
        if (mA.length != mB.length) return false;
        for (int i = 0; i < mA.length; i++) {
            if (!Complejos.aproximadamenteIguales(mA[i], mB[i], tolPol, mathContext)) return false;
        }
        return true;
    }

    /** Para hermíticas, la congruencia se decide por la inercia de Sylvester. */
    public final boolean esCongruenteCon(MatrizCompleja otra) {
        M b = comoEste(otra);
        if (!esHermitica() || !b.esHermitica() || filas() != b.filas()) return false;
        return Arrays.equals(inercia(), b.inercia());
    }

    public final boolean esDiagonalmenteDominantePorFilas() {
        if (!esCuadrada()) return false;
        for (int i = 0; i < filas(); i++) {
            BigDecimal suma = BigDecimal.ZERO;
            for (int j = 0; j < columnas(); j++) if (i != j) suma = suma.add(get(i, j).abs(mathContext), mathContext);
            if (get(i, i).abs(mathContext).compareTo(suma) < 0) return false;
        }
        return true;
    }

    public final boolean esDiagonalmenteDominantePorColumnas() { return traspuesta().esDiagonalmenteDominantePorFilas(); }

    public final boolean esEstrictamenteDiagonalmenteDominante() {
        if (!esCuadrada()) return false;
        for (int i = 0; i < filas(); i++) {
            BigDecimal suma = BigDecimal.ZERO;
            for (int j = 0; j < columnas(); j++) if (i != j) suma = suma.add(get(i, j).abs(mathContext), mathContext);
            if (get(i, i).abs(mathContext).compareTo(suma) <= 0) return false;
        }
        return true;
    }

    public final boolean esHermiticaDefinidaPositiva() { return esHermitica() && esDefinidaPositiva(); }
    public final boolean esNormalAproximadamente(BigDecimal tol) {
        Complejos.validarTolerancia(tol);
        return esCuadrada() && producto(adjuntaHermitica()).aproximadamenteIgual(adjuntaHermitica().producto(this), tol);
    }

    public final boolean esUnitariaAproximadamente(BigDecimal tol) {
        Complejos.validarTolerancia(tol);
        return esCuadrada() && adjuntaHermitica().producto(this).aproximadamenteIgual(identidadInterna(filas()), tol);
    }

    public final boolean igualExacta(MatrizCompleja otra) {
        if (otra == null || filas() != otra.filas() || columnas() != otra.columnas()) return false;
        for (int i = 0; i < filas(); i++) for (int j = 0; j < columnas(); j++)
            if (!get(i, j).equals(otra.get(i, j))) return false;
        return true;
    }

    public final boolean aproximadamenteIgual(MatrizCompleja otra, BigDecimal tol) {
        Complejos.validarTolerancia(tol);
        if (otra == null || filas() != otra.filas() || columnas() != otra.columnas()) return false;
        for (int i = 0; i < filas(); i++) for (int j = 0; j < columnas(); j++)
            if (!Complejos.aproximadamenteIguales(get(i, j), otra.get(i, j), tol, mathContext)) return false;
        return true;
    }

    private boolean todosReales() {
        for (int i = 0; i < filas(); i++) for (int j = 0; j < columnas(); j++) if (!cero(BigComplex.valueOf(get(i, j).im))) return false;
        return true;
    }

    public final M intercambiarFilas(int i, int j) {
        validarIndice(i, 0); validarIndice(j, 0);
        BigComplex[][] d = copiaDatos();
        BigComplex[] tmp = d[i]; d[i] = d[j]; d[j] = tmp;
        return crear(d, mathContext, tolerancia);
    }

    public final M multiplicarFila(int i, BigComplex escalarNoNulo) {
        validarIndice(i, 0);
        if (escalarNoNulo == null || cero(escalarNoNulo))
            throw new DivisionPorCeroException("La operación elemental debe ser reversible");
        BigComplex[][] d = copiaDatos();
        for (int j = 0; j < columnas(); j++) d[i][j] = r(d[i][j].multiply(escalarNoNulo, mathContext));
        return crear(d, mathContext, tolerancia);
    }

    public final M sumarMultiploDeFila(int origen, int destino, BigComplex escalar) {
        validarIndice(origen, 0); validarIndice(destino, 0); Objects.requireNonNull(escalar);
        if (origen == destino) throw new OperacionNoDefinidaException("La operación elemental exige filas origen y destino distintas");
        BigComplex[][] d = copiaDatos();
        for (int j = 0; j < columnas(); j++)
            d[destino][j] = r(d[destino][j].add(d[origen][j].multiply(escalar, mathContext), mathContext));
        return crear(d, mathContext, tolerancia);
    }

    public final M intercambiarColumnas(int i, int j) {
        validarIndice(0, i); validarIndice(0, j);
        BigComplex[][] d = copiaDatos();
        for (int f = 0; f < filas(); f++) {
            BigComplex tmp = d[f][i]; d[f][i] = d[f][j]; d[f][j] = tmp;
        }
        return crear(d, mathContext, tolerancia);
    }

    public final M multiplicarColumna(int j, BigComplex escalarNoNulo) {
        validarIndice(0, j);
        if (escalarNoNulo == null || cero(escalarNoNulo))
            throw new DivisionPorCeroException("La operación elemental debe ser reversible");
        BigComplex[][] d = copiaDatos();
        for (int i = 0; i < filas(); i++) d[i][j] = r(d[i][j].multiply(escalarNoNulo, mathContext));
        return crear(d, mathContext, tolerancia);
    }

    public final M sumarMultiploDeColumna(int origen, int destino, BigComplex escalar) {
        validarIndice(0, origen); validarIndice(0, destino); Objects.requireNonNull(escalar);
        if (origen == destino) throw new OperacionNoDefinidaException("La operación elemental exige columnas origen y destino distintas");
        BigComplex[][] d = copiaDatos();
        for (int i = 0; i < filas(); i++)
            d[i][destino] = r(d[i][destino].add(d[i][origen].multiply(escalar, mathContext), mathContext));
        return crear(d, mathContext, tolerancia);
    }

    public final M matrizElementalIntercambio(int n, int i, int j) {
        if (n <= 0) throw new DimensionMatrizException("El orden de la matriz elemental debe ser positivo");
        return identidadInterna(n).intercambiarFilas(i, j);
    }

    public final M matrizElementalEscalado(int n, int fila, BigComplex escalar) {
        if (n <= 0) throw new DimensionMatrizException("El orden de la matriz elemental debe ser positivo");
        return identidadInterna(n).multiplicarFila(fila, escalar);
    }

    public final M matrizElementalSuma(int n, int origen, int destino, BigComplex escalar) {
        if (n <= 0) throw new DimensionMatrizException("El orden de la matriz elemental debe ser positivo");
        return identidadInterna(n).sumarMultiploDeFila(origen, destino, escalar);
    }

    public final M aplicarOperacionesElementales(List<OperacionElemental> operaciones) {
        M resultado = comoEste(this);
        for (OperacionElemental op : List.copyOf(operaciones)) resultado = op.aplicar(resultado);
        return resultado;
    }

    /** Operación funcional y verificable sobre una matriz concreta. */
    @FunctionalInterface
    public interface OperacionElemental {
        <T extends AbstractMatriz<T>> T aplicar(T matriz);
    }

    public final M formaEscalonada() { return formaEscalonadaConDetalles().matriz(); }
    public final M formaEscalonadaReducida() { return eliminacion(true).matriz(); }
    public final M rref() { return formaEscalonadaReducida(); }
    public final M eliminacionGauss() { return formaEscalonada(); }
    public final M eliminacionGaussJordan() { return formaEscalonadaReducida(); }
    public final M reduccionPorColumnas() { return traspuesta().formaEscalonadaReducida().traspuesta(); }
    public final M pivoteoParcial() { return eliminacion(false).matriz(); }

    /** Eliminación gaussiana con pivoteo total (intercambio de filas y columnas). */
    public final M pivoteoTotal() {
        BigComplex[][] a = copiaDatos();
        int kMax = Math.min(filas(), columnas());
        for (int k = 0; k < kMax; k++) {
            int mejorI = k, mejorJ = k;
            BigDecimal mejorAbs = BigDecimal.ZERO;
            for (int i = k; i < filas(); i++) {
                for (int j = k; j < columnas(); j++) {
                    BigDecimal abs = a[i][j].abs(mathContext);
                    if (abs.compareTo(mejorAbs) > 0) {
                        mejorAbs = abs;
                        mejorI = i;
                        mejorJ = j;
                    }
                }
            }
            if (mejorAbs.compareTo(tolerancia) <= 0) break;
            if (mejorI != k) {
                BigComplex[] tmp = a[k]; a[k] = a[mejorI]; a[mejorI] = tmp;
            }
            if (mejorJ != k) {
                for (int i = 0; i < filas(); i++) {
                    BigComplex tmp = a[i][k]; a[i][k] = a[i][mejorJ]; a[i][mejorJ] = tmp;
                }
            }
            BigComplex pivote = a[k][k];
            for (int i = k + 1; i < filas(); i++) {
                if (cero(a[i][k])) continue;
                BigComplex factor = a[i][k].divide(pivote, mathContext);
                for (int j = k + 1; j < columnas(); j++) {
                    a[i][j] = r(a[i][j].subtract(factor.multiply(a[k][j], mathContext), mathContext));
                }
                a[i][k] = ZERO;
            }
        }
        return crear(a, mathContext, tolerancia);
    }

    /** Eliminación gaussiana con pivoteo parcial escalado por la norma infinito de cada fila. */
    public final M pivoteoEscalado() {
        BigComplex[][] a = copiaDatos();
        BigDecimal[] escalas = new BigDecimal[filas()];
        for (int i = 0; i < filas(); i++) {
            BigDecimal max = BigDecimal.ZERO;
            for (int j = 0; j < columnas(); j++) max = max.max(a[i][j].abs(mathContext));
            escalas[i] = max;
        }
        int filaPivote = 0;
        for (int col = 0; col < columnas() && filaPivote < filas(); col++) {
            int mejor = -1;
            BigDecimal mejorRatio = BigDecimal.ZERO;
            for (int i = filaPivote; i < filas(); i++) {
                if (escalas[i].compareTo(tolerancia) <= 0) continue;
                BigDecimal abs = a[i][col].abs(mathContext);
                if (abs.compareTo(tolerancia) <= 0) continue;
                BigDecimal ratio = abs.divide(escalas[i], mathContext);
                if (mejor == -1 || ratio.compareTo(mejorRatio) > 0) {
                    mejor = i;
                    mejorRatio = ratio;
                }
            }
            if (mejor == -1) continue;
            if (mejor != filaPivote) {
                BigComplex[] tmp = a[mejor]; a[mejor] = a[filaPivote]; a[filaPivote] = tmp;
                BigDecimal tmpS = escalas[mejor]; escalas[mejor] = escalas[filaPivote]; escalas[filaPivote] = tmpS;
            }
            BigComplex pivote = a[filaPivote][col];
            for (int i = filaPivote + 1; i < filas(); i++) {
                if (cero(a[i][col])) continue;
                BigComplex factor = a[i][col].divide(pivote, mathContext);
                for (int j = col + 1; j < columnas(); j++) {
                    a[i][j] = r(a[i][j].subtract(factor.multiply(a[filaPivote][j], mathContext), mathContext));
                }
                a[i][col] = ZERO;
            }
            filaPivote++;
        }
        return crear(a, mathContext, tolerancia);
    }
    public final ResultadoEliminacion<M> formaEscalonadaConDetalles() { return eliminacion(false); }

    private ResultadoEliminacion<M> eliminacion(boolean reducida) {
        BigComplex[][] a = copiaDatos();
        List<String> ops = new ArrayList<>();
        List<Integer> perm = new ArrayList<>();
        for (int i = 0; i < filas(); i++) perm.add(i);
        List<int[]> pivotes = new ArrayList<>();
        List<BigDecimal> escalas = new ArrayList<>();
        int signo = 1, filaPivote = 0;
        for (int col = 0; col < columnas() && filaPivote < filas(); col++) {
            int mejor = filaPivote;
            BigDecimal mejorAbs = a[mejor][col].abs(mathContext);
            for (int i = filaPivote + 1; i < filas(); i++) {
                BigDecimal abs = a[i][col].abs(mathContext);
                if (abs.compareTo(mejorAbs) > 0) { mejor = i; mejorAbs = abs; }
            }
            if (mejorAbs.compareTo(tolerancia) <= 0) continue;
            if (mejor != filaPivote) {
                BigComplex[] tmp = a[mejor]; a[mejor] = a[filaPivote]; a[filaPivote] = tmp;
                Collections.swap(perm, mejor, filaPivote);
                signo = -signo; ops.add("F" + mejor + " <-> F" + filaPivote);
            }
            BigComplex pivote = a[filaPivote][col];
            escalas.add(pivote.abs(mathContext));
            if (reducida) {
                for (int j = col; j < columnas(); j++) a[filaPivote][j] = r(a[filaPivote][j].divide(pivote, mathContext));
                ops.add("F" + filaPivote + " /= " + pivote);
                pivote = ONE;
            }
            int desde = reducida ? 0 : filaPivote + 1;
            for (int i = desde; i < filas(); i++) {
                if (i == filaPivote || cero(a[i][col])) continue;
                BigComplex factor = a[i][col].divide(pivote, mathContext);
                for (int j = col; j < columnas(); j++)
                    a[i][j] = r(a[i][j].subtract(factor.multiply(a[filaPivote][j], mathContext), mathContext));
                a[i][col] = ZERO;
                ops.add("F" + i + " -= (" + factor + ")F" + filaPivote);
            }
            pivotes.add(new int[]{filaPivote, col});
            filaPivote++;
        }
        List<Integer> cols = pivotes.stream().map(p -> p[1]).toList();
        List<Integer> libres = new ArrayList<>();
        for (int j = 0; j < columnas(); j++) if (!cols.contains(j)) libres.add(j);
        return new ResultadoEliminacion<>(crear(a, mathContext, tolerancia), ops, perm, pivotes,
                signo, escalas, tolerancia, pivotes.size(), cols, libres);
    }

    public final List<int[]> posicionesPivote() {
        return formaEscalonadaConDetalles().pivotes();
    }

    public final List<Integer> columnasPivote() { return formaEscalonadaConDetalles().columnasPivote(); }
    public final List<Integer> variablesLibres() { return formaEscalonadaConDetalles().variablesLibres(); }
    public final int numeroDePivotes() { return rango(); }
    public final int rango() { return formaEscalonadaConDetalles().rango(); }
    public final int rangoPorGauss() { return rango(); }
    public final int rangoPorSVD() {
        ResultadoSVD<M> svd = descomposicionSVD();
        int k = Math.min(filas(), columnas());
        BigDecimal umbral = tolerancia.multiply(BigDecimal.valueOf(100), mathContext);
        int r = 0;
        for (int i = 0; i < k; i++) {
            if (svd.sigma().get(i, i).re.compareTo(umbral) > 0) r++;
        }
        return r;
    }

    public final int rangoPorMenores() {
        int max = Math.min(filas(), columnas());
        for (int k = max; k >= 1; k--) {
            for (int[] rs : combinaciones(filas(), k))
                for (int[] cs : combinaciones(columnas(), k))
                    if (!cero(extraerFilas(rs).extraerColumnas(cs).determinante())) return k;
        }
        return 0;
    }

    private static List<int[]> combinaciones(int n, int k) {
        List<int[]> salida = new ArrayList<>();
        combinarRec(n, k, 0, new int[k], 0, salida);
        return salida;
    }

    private static void combinarRec(int n, int k, int inicio, int[] actual, int p, List<int[]> salida) {
        if (p == k) { salida.add(actual.clone()); return; }
        for (int i = inicio; i <= n - (k - p); i++) {
            actual[p] = i;
            combinarRec(n, k, i + 1, actual, p + 1, salida);
        }
    }

    public final int nulidad() { return columnas() - rango(); }

    public final BigComplex determinante() { return determinanteGauss(); }

    public final BigComplex determinanteGauss() {
        exigirCuadrada();
        BigComplex[][] a = copiaDatos();
        BigComplex det = ONE;
        int signo = 1;
        for (int k = 0; k < filas(); k++) {
            int p = k;
            for (int i = k + 1; i < filas(); i++)
                if (a[i][k].abs(mathContext).compareTo(a[p][k].abs(mathContext)) > 0) p = i;
            if (cero(a[p][k])) return ZERO;
            if (p != k) { BigComplex[] tmp = a[p]; a[p] = a[k]; a[k] = tmp; signo = -signo; }
            BigComplex piv = a[k][k];
            det = r(det.multiply(piv, mathContext));
            for (int i = k + 1; i < filas(); i++) {
                BigComplex factor = a[i][k].divide(piv, mathContext);
                for (int j = k + 1; j < filas(); j++)
                    a[i][j] = r(a[i][j].subtract(factor.multiply(a[k][j], mathContext), mathContext));
            }
        }
        return signo < 0 ? det.negate() : det;
    }

    public final BigComplex determinanteLaplace() {
        exigirCuadrada();
        if (filas() == 1) return get(0, 0);
        if (filas() == 2) return determinante2x2();
        BigComplex s = ZERO;
        for (int j = 0; j < columnas(); j++) s = s.add(get(0, j).multiply(cofactor(0, j), mathContext), mathContext);
        return r(s);
    }

    /** Determinante mediante factorización LUP: det(A) = signo(P) · ∏ u_ii. */
    public final BigComplex determinanteLU() {
        exigirCuadrada();
        try {
            ResultadoLU<M> lu = descomposicionLUP();
            BigComplex det = lu.signo() < 0 ? Complejos.MINUS_ONE : ONE;
            for (int i = 0; i < filas(); i++) det = r(det.multiply(lu.u().get(i, i), mathContext));
            return det;
        } catch (MatrizSingularException e) {
            return ZERO;
        }
    }

    /** Algoritmo de Bareiss libre de fracciones (identidad de Sylvester). */
    public final BigComplex determinanteBareiss() {
        exigirCuadrada();
        int n = filas();
        BigComplex[][] a = copiaDatos();
        BigComplex prevPivote = ONE;
        int signo = 1;
        for (int k = 0; k < n - 1; k++) {
            if (cero(a[k][k])) {
                int p = k + 1;
                while (p < n && cero(a[p][k])) p++;
                if (p == n) return ZERO;
                BigComplex[] tmp = a[k]; a[k] = a[p]; a[p] = tmp;
                signo = -signo;
            }
            BigComplex piv = a[k][k];
            for (int i = k + 1; i < n; i++) {
                for (int j = k + 1; j < n; j++) {
                    BigComplex num = a[i][j].multiply(piv, mathContext)
                            .subtract(a[i][k].multiply(a[k][j], mathContext), mathContext);
                    a[i][j] = r(num.divide(prevPivote, mathContext));
                }
            }
            prevPivote = piv;
        }
        BigComplex det = a[n - 1][n - 1];
        return r(signo < 0 ? det.negate() : det);
    }

    /** Determinante mediante Cholesky para matrices hermíticas definidas positivas: (∏ l_ii)². */
    public final BigComplex determinanteCholesky() {
        ResultadoLU<M> ch = descomposicionCholesky();
        BigComplex prod = ONE;
        for (int i = 0; i < filas(); i++) prod = r(prod.multiply(ch.l().get(i, i), mathContext));
        return r(prod.multiply(prod, mathContext));
    }

    /** Determinante mediante factorización QR de Householder: det(Q) · ∏ r_ii. */
    public final BigComplex determinanteQR() {
        exigirCuadrada();
        ResultadoQR<M> qr = descomposicionQRHouseholder();
        BigComplex prodR = ONE;
        for (int i = 0; i < filas(); i++) prodR = r(prodR.multiply(qr.r().get(i, i), mathContext));
        if (cero(prodR)) return ZERO;
        return r(qr.q().determinanteGauss().multiply(prodR, mathContext));
    }

    public final BigComplex determinante2x2() {
        if (filas() != 2 || columnas() != 2) throw new DimensionMatrizException("Se requiere tamaño 2x2");
        return r(get(0, 0).multiply(get(1, 1), mathContext)
                .subtract(get(0, 1).multiply(get(1, 0), mathContext), mathContext));
    }

    /** Regla directa de Sarrus de seis términos para matrices 3×3. */
    public final BigComplex determinante3x3Sarrus() {
        if (filas() != 3 || columnas() != 3) throw new DimensionMatrizException("Sarrus solo se define para 3x3");
        BigComplex p1 = get(0, 0).multiply(get(1, 1), mathContext).multiply(get(2, 2), mathContext);
        BigComplex p2 = get(0, 1).multiply(get(1, 2), mathContext).multiply(get(2, 0), mathContext);
        BigComplex p3 = get(0, 2).multiply(get(1, 0), mathContext).multiply(get(2, 1), mathContext);
        BigComplex n1 = get(0, 2).multiply(get(1, 1), mathContext).multiply(get(2, 0), mathContext);
        BigComplex n2 = get(0, 0).multiply(get(1, 2), mathContext).multiply(get(2, 1), mathContext);
        BigComplex n3 = get(0, 1).multiply(get(1, 0), mathContext).multiply(get(2, 2), mathContext);
        return r(p1.add(p2, mathContext).add(p3, mathContext)
                .subtract(n1, mathContext).subtract(n2, mathContext).subtract(n3, mathContext));
    }

    public final M menor(int fila, int columna) {
        exigirCuadrada(); validarIndice(fila, columna);
        if (filas() == 1) throw new OperacionNoDefinidaException("El menor 0x0 no se materializa");
        return eliminarFilaYColumna(fila, columna);
    }

    public final BigComplex cofactor(int fila, int columna) {
        exigirCuadrada(); validarIndice(fila, columna);
        BigComplex det = filas() == 1 ? ONE : menor(fila, columna).determinante();
        return ((fila + columna) & 1) == 0 ? det : det.negate();
    }

    public final M matrizDeMenores() {
        exigirCuadrada();
        BigComplex[][] d = new BigComplex[filas()][columnas()];
        for (int i = 0; i < filas(); i++) for (int j = 0; j < columnas(); j++)
            d[i][j] = filas() == 1 ? ONE : menor(i, j).determinante();
        return crear(d, mathContext, tolerancia);
    }

    public final M matrizDeCofactores() {
        exigirCuadrada();
        BigComplex[][] d = new BigComplex[filas()][columnas()];
        for (int i = 0; i < filas(); i++) for (int j = 0; j < columnas(); j++) d[i][j] = cofactor(i, j);
        return crear(d, mathContext, tolerancia);
    }

    public final M adjuntaClasica() { return matrizDeCofactores().traspuesta(); }

    public final List<BigComplex> menoresPrincipalesLideres() {
        exigirCuadrada();
        List<BigComplex> salida = new ArrayList<>();
        for (int k = 1; k <= filas(); k++) salida.add(submatriz(0, k, 0, k).determinante());
        return List.copyOf(salida);
    }

    public final List<BigComplex> menoresPrincipales() {
        exigirCuadrada();
        List<BigComplex> salida = new ArrayList<>();
        for (int k = 1; k <= filas(); k++)
            for (int[] idx : combinaciones(filas(), k)) salida.add(extraerFilas(idx).extraerColumnas(idx).determinante());
        return List.copyOf(salida);
    }

    public final M complementoDeSchur(int corte) {
        exigirCuadrada();
        if (corte <= 0 || corte >= filas()) throw new DimensionMatrizException("Corte de bloque inválido");
        M a = submatriz(0, corte, 0, corte);
        M b = submatriz(0, corte, corte, columnas());
        M c = submatriz(corte, filas(), 0, corte);
        M d = submatriz(corte, filas(), corte, columnas());
        return d.resta(c.producto(a.inversa()).producto(b));
    }

    public final M complementoSchur(int corte) { return complementoDeSchur(corte); }

    public final BigComplex determinantePorBloques(int corte) {
        exigirCuadrada();
        if (corte <= 0 || corte >= filas()) throw new DimensionMatrizException("Corte de bloque inválido");
        M a = submatriz(0, corte, 0, corte);
        return r(a.determinante().multiply(complementoDeSchur(corte).determinante(), mathContext));
    }

    public final M inversa() { return inversaGaussJordan(); }

    public final M inversaGaussJordan() {
        exigirCuadrada();
        int n = filas();
        BigComplex[][] aug = new BigComplex[n][2 * n];
        for (int i = 0; i < n; i++) for (int j = 0; j < 2 * n; j++)
            aug[i][j] = j < n ? get(i, j) : (j - n == i ? ONE : ZERO);
        for (int k = 0; k < n; k++) {
            int p = k;
            for (int i = k + 1; i < n; i++)
                if (aug[i][k].abs(mathContext).compareTo(aug[p][k].abs(mathContext)) > 0) p = i;
            if (cero(aug[p][k])) throw new MatrizSingularException("La matriz es singular");
            BigComplex[] tmp = aug[p]; aug[p] = aug[k]; aug[k] = tmp;
            BigComplex piv = aug[k][k];
            for (int j = 0; j < 2 * n; j++) aug[k][j] = r(aug[k][j].divide(piv, mathContext));
            for (int i = 0; i < n; i++) if (i != k) {
                BigComplex factor = aug[i][k];
                for (int j = 0; j < 2 * n; j++)
                    aug[i][j] = r(aug[i][j].subtract(factor.multiply(aug[k][j], mathContext), mathContext));
            }
        }
        BigComplex[][] inv = new BigComplex[n][n];
        for (int i = 0; i < n; i++) System.arraycopy(aug[i], n, inv[i], 0, n);
        return crear(inv, mathContext, tolerancia);
    }

    public final M inversaPorAdjunta() {
        BigComplex det = determinante();
        if (cero(det)) throw new MatrizSingularException("La matriz es singular");
        return adjuntaClasica().dividirPorEscalar(det);
    }

    /** Inversa mediante factorización LUP y sustituciones triangulares hacia adelante y hacia atrás. */
    public final M inversaLU() {
        ResultadoLU<M> lu = descomposicionLUP();
        M y = lu.l().sustitucionAdelante(lu.p());
        return lu.u().sustitucionAtras(y);
    }

    public final M inversaDiagonal() {
        if (!esCuadrada() || !esDiagonal()) throw new OperacionNoDefinidaException("Se requiere matriz diagonal cuadrada");
        BigComplex[][] d = nuevosDatos(filas(), filas(), ZERO);
        for (int i = 0; i < filas(); i++) {
            if (cero(get(i, i))) throw new MatrizSingularException("Cero diagonal");
            d[i][i] = get(i, i).reciprocal(mathContext);
        }
        return crear(d, mathContext, tolerancia);
    }

    /** Inversa directa de una matriz triangular cuadrada mediante sustitución triangular O(n³/3). */
    public final M inversaTriangular() {
        exigirCuadrada();
        if (esTriangularInferior()) return sustitucionAdelante(identidadInterna(filas()));
        if (esTriangularSuperior()) return sustitucionAtras(identidadInterna(filas()));
        throw new OperacionNoDefinidaException("Se requiere matriz triangular cuadrada");
    }

    /** Inversa mediante Cholesky para matrices hermíticas definidas positivas: (L⁻¹)* · L⁻¹. */
    public final M inversaCholesky() {
        ResultadoLU<M> ch = descomposicionCholesky();
        M lInv = ch.l().inversaTriangular();
        return lInv.adjuntaHermitica().producto(lInv);
    }

    /** Inversa iterativa de Newton-Schulz: X_{k+1} = X_k · (2I - A·X_k). */
    public final M inversaNewtonSchulz(BigDecimal tol, int maxIteraciones) {
        exigirCuadrada();
        Complejos.validarTolerancia(tol);
        if (maxIteraciones <= 0) throw new IllegalArgumentException("Máximo de iteraciones no positivo");
        if (esSingular()) throw new MatrizSingularException("La matriz es singular");
        BigDecimal escala = normaUno().multiply(normaInfinito(), mathContext);
        M x = adjuntaHermitica().dividirPorEscalar(escala);
        M dosI = identidadInterna(filas()).productoEscalar(BigDecimal.TWO);
        M id = identidadInterna(filas());
        for (int it = 0; it < maxIteraciones; it++) {
            x = x.producto(dosI.resta(producto(x)));
            if (producto(x).distanciaFrobenius(id).compareTo(tol) <= 0) return x;
        }
        throw new comun.excepciones.ConvergenciaException("Newton-Schulz no alcanzó la tolerancia");
    }

    /** Actualización de rango uno de la inversa (Sherman-Morrison): (A + u·v*)⁻¹. */
    public final M inversaShermanMorrison(BigComplex[] u, BigComplex[] v) {
        exigirCuadrada();
        Objects.requireNonNull(u, "El vector u no puede ser null");
        Objects.requireNonNull(v, "El vector v no puede ser null");
        if (u.length != filas() || v.length != filas())
            throw new DimensionMatrizException("Los vectores deben tener longitud " + filas());
        BigComplex[][] uCol = new BigComplex[filas()][1], vCol = new BigComplex[filas()][1];
        for (int i = 0; i < filas(); i++) {
            uCol[i][0] = Objects.requireNonNull(u[i]);
            vCol[i][0] = Objects.requireNonNull(v[i]);
        }
        M aInv = inversa();
        M um = crear(uCol, mathContext, tolerancia);
        M vm = crear(vCol, mathContext, tolerancia);
        M aInvU = aInv.producto(um);
        M vhAInv = vm.adjuntaHermitica().producto(aInv);
        BigComplex gamma = ONE.add(vm.adjuntaHermitica().producto(aInvU).get(0, 0), mathContext);
        if (cero(gamma)) throw new MatrizSingularException("La actualización A + u·v* es singular");
        return aInv.resta(aInvU.producto(vhAInv).dividirPorEscalar(gamma));
    }

    public final M inversaPorBloques(int corte) {
        exigirCuadrada();
        if (corte <= 0 || corte >= filas()) throw new DimensionMatrizException("Corte de bloque inválido");
        M a = submatriz(0, corte, 0, corte), b = submatriz(0, corte, corte, columnas());
        M c = submatriz(corte, filas(), 0, corte), d = submatriz(corte, filas(), corte, columnas());
        M ai = a.inversa(), s = d.resta(c.producto(ai).producto(b)), si = s.inversa();
        M x11 = ai.suma(ai.producto(b).producto(si).producto(c).producto(ai));
        M x12 = ai.producto(b).producto(si).opuesta();
        M x21 = si.producto(c).producto(ai).opuesta();
        return ensamblarBloques(new MatrizCompleja[][]{{x11, x12}, {x21, si}});
    }

    public final M inversaPorBloques() {
        exigirCuadrada();
        if (filas() == 1) return inversaDiagonal();
        return inversaPorBloques(filas() / 2);
    }

    /**
     * Moore-Penrose mediante ecuaciones normales de rango completo. Para rango
     * deficiente se aplica regularización de Tikhonov decreciente, verificando
     * las cuatro identidades antes de aceptar el resultado.
     */
    public final M pseudoinversaMoorePenrose() {
        M ah = adjuntaHermitica();
        if (tieneRangoCompletoPorColumnas()) return ah.producto(this).inversa().producto(ah);
        if (tieneRangoCompletoPorFilas()) return ah.producto(producto(ah).inversa());
        BigDecimal lambda = BigDecimal.ONE.scaleByPowerOfTen(-Math.max(4, mathContext.getPrecision() / 3));
        M gram = ah.producto(this);
        for (int intento = 0; intento < 8; intento++) {
            M reg = gram.suma(identidadInterna(columnas()).productoEscalar(lambda));
            M pinv = reg.inversa().producto(ah);
            if (verificarPseudoinversa(pinv, tolerancia.multiply(BigDecimal.valueOf(100), mathContext))) return pinv;
            lambda = lambda.divide(BigDecimal.TEN, mathContext);
        }
        // Límite exacto útil para la matriz nula.
        if (esNula()) return crear(nuevosDatos(columnas(), filas(), ZERO), mathContext, tolerancia);
        throw new OperacionNoDefinidaException("La precisión actual no certifica la pseudoinversa de rango deficiente");
    }

    public final M inversaGeneralizada() { return pseudoinversaMoorePenrose(); }
    public final M resolverAXigualB(MatrizCompleja b) { return resolver(b); }
    public final M resolverXAigualB(MatrizCompleja b) {
        return adjuntaHermitica().resolver(comoEste(b).adjuntaHermitica()).adjuntaHermitica();
    }
    public final M resolverAXBigualC(MatrizCompleja b, MatrizCompleja c) {
        exigirCuadrada();
        mismaPolitica(b);
        mismaPolitica(c);
        M bm = comoEste(b);
        bm.exigirCuadrada();
        if (c.filas() != filas() || c.columnas() != bm.columnas())
            throw new DimensionMatrizException("Dimensiones incompatibles en A·X·B = C");
        return inversa().producto(c).producto(bm.inversa());
    }
    public final M dividirPorDerecha(MatrizCompleja b) { return producto(comoEste(b).inversa()); }
    public final M dividirPorIzquierda(MatrizCompleja b) { return comoEste(b).resolver(this); }

    /** Sustitución hacia adelante para sistemas L·X = B con L triangular inferior invertible. */
    public final M sustitucionAdelante(MatrizCompleja b) {
        exigirCuadrada();
        mismaPolitica(b);
        if (!esTriangularInferior()) throw new OperacionNoDefinidaException("La sustitución hacia adelante exige matriz triangular inferior");
        if (b.filas() != filas()) throw new DimensionMatrizException("Término independiente incompatible");
        int n = filas(), cols = b.columnas();
        BigComplex[][] x = new BigComplex[n][cols];
        for (int i = 0; i < n; i++) {
            BigComplex diag = get(i, i);
            if (cero(diag)) throw new MatrizSingularException("Diagonal nula en sustitución hacia adelante");
            for (int c = 0; c < cols; c++) {
                BigComplex suma = b.get(i, c);
                for (int j = 0; j < i; j++) suma = suma.subtract(get(i, j).multiply(x[j][c], mathContext), mathContext);
                x[i][c] = r(suma.divide(diag, mathContext));
            }
        }
        return crear(x, mathContext, tolerancia);
    }

    /** Sustitución hacia atrás para sistemas U·X = B con U triangular superior invertible. */
    public final M sustitucionAtras(MatrizCompleja b) {
        exigirCuadrada();
        mismaPolitica(b);
        if (!esTriangularSuperior()) throw new OperacionNoDefinidaException("La sustitución hacia atrás exige matriz triangular superior");
        if (b.filas() != filas()) throw new DimensionMatrizException("Término independiente incompatible");
        int n = filas(), cols = b.columnas();
        BigComplex[][] x = new BigComplex[n][cols];
        for (int i = n - 1; i >= 0; i--) {
            BigComplex diag = get(i, i);
            if (cero(diag)) throw new MatrizSingularException("Diagonal nula en sustitución hacia atrás");
            for (int c = 0; c < cols; c++) {
                BigComplex suma = b.get(i, c);
                for (int j = i + 1; j < n; j++) suma = suma.subtract(get(i, j).multiply(x[j][c], mathContext), mathContext);
                x[i][c] = r(suma.divide(diag, mathContext));
            }
        }
        return crear(x, mathContext, tolerancia);
    }

    public final M resolver(BigComplex[] b) {
        Objects.requireNonNull(b);
        if (b.length != filas()) throw new DimensionMatrizException("Término independiente incompatible");
        BigComplex[][] d = new BigComplex[filas()][1];
        for (int i = 0; i < filas(); i++) d[i][0] = Objects.requireNonNull(b[i]);
        return resolver(crear(d, mathContext, tolerancia));
    }

    public final M resolver(MatrizCompleja b) {
        ResultadoSistema<M> resultado = discutirSistema(b);
        if (resultado.tipo() == TipoSolucion.NINGUNA)
            throw new OperacionNoDefinidaException("El sistema es incompatible");
        return resultado.solucionParticular();
    }

    /** Resolución de sistemas cuadrados compatibles determinados por eliminación gaussiana con pivoteo parcial y sustitución atrás. */
    public final M resolverPorGauss(MatrizCompleja b) {
        exigirCuadrada();
        mismaPolitica(b);
        if (b.filas() != filas()) throw new DimensionMatrizException("Término independiente incompatible");
        int n = filas(), m = b.columnas();
        BigComplex[][] aug = new BigComplex[n][n + m];
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) aug[i][j] = get(i, j);
            for (int j = 0; j < m; j++) aug[i][n + j] = b.get(i, j);
        }
        for (int k = 0; k < n; k++) {
            int p = k;
            for (int i = k + 1; i < n; i++)
                if (aug[i][k].abs(mathContext).compareTo(aug[p][k].abs(mathContext)) > 0) p = i;
            if (cero(aug[p][k])) throw new MatrizSingularException("Sistema singular en eliminación de Gauss");
            if (p != k) { BigComplex[] tmp = aug[k]; aug[k] = aug[p]; aug[p] = tmp; }
            BigComplex piv = aug[k][k];
            for (int i = k + 1; i < n; i++) {
                if (cero(aug[i][k])) continue;
                BigComplex f = aug[i][k].divide(piv, mathContext);
                for (int j = k + 1; j < n + m; j++)
                    aug[i][j] = r(aug[i][j].subtract(f.multiply(aug[k][j], mathContext), mathContext));
                aug[i][k] = ZERO;
            }
        }
        BigComplex[][] x = new BigComplex[n][m];
        for (int i = n - 1; i >= 0; i--) {
            for (int c = 0; c < m; c++) {
                BigComplex s = aug[i][n + c];
                for (int j = i + 1; j < n; j++) s = s.subtract(aug[i][j].multiply(x[j][c], mathContext), mathContext);
                x[i][c] = r(s.divide(aug[i][i], mathContext));
            }
        }
        return crear(x, mathContext, tolerancia);
    }

    /** Resolución directa de sistemas cuadrados determinados mediante Gauss-Jordan sobre [A | B]. */
    public final M resolverPorGaussJordan(MatrizCompleja b) {
        exigirCuadrada();
        mismaPolitica(b);
        if (b.filas() != filas()) throw new DimensionMatrizException("Término independiente incompatible");
        int n = filas(), m = b.columnas();
        BigComplex[][] aug = new BigComplex[n][n + m];
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) aug[i][j] = get(i, j);
            for (int j = 0; j < m; j++) aug[i][n + j] = b.get(i, j);
        }
        for (int k = 0; k < n; k++) {
            int p = k;
            for (int i = k + 1; i < n; i++)
                if (aug[i][k].abs(mathContext).compareTo(aug[p][k].abs(mathContext)) > 0) p = i;
            if (cero(aug[p][k])) throw new MatrizSingularException("Sistema singular en Gauss-Jordan");
            if (p != k) { BigComplex[] tmp = aug[k]; aug[k] = aug[p]; aug[p] = tmp; }
            BigComplex piv = aug[k][k];
            for (int j = k; j < n + m; j++) aug[k][j] = r(aug[k][j].divide(piv, mathContext));
            for (int i = 0; i < n; i++) {
                if (i == k || cero(aug[i][k])) continue;
                BigComplex f = aug[i][k];
                for (int j = k; j < n + m; j++)
                    aug[i][j] = r(aug[i][j].subtract(f.multiply(aug[k][j], mathContext), mathContext));
                aug[i][k] = ZERO;
            }
        }
        BigComplex[][] x = new BigComplex[n][m];
        for (int i = 0; i < n; i++) System.arraycopy(aug[i], n, x[i], 0, m);
        return crear(x, mathContext, tolerancia);
    }

    /** Resolución de sistemas cuadrados mediante factorización LUP y sustituciones triangulares. */
    public final M resolverPorLU(MatrizCompleja b) {
        exigirCuadrada();
        mismaPolitica(b);
        if (b.filas() != filas()) throw new DimensionMatrizException("Término independiente incompatible");
        ResultadoLU<M> lu = descomposicionLUP();
        M y = lu.l().sustitucionAdelante(lu.p().producto(b));
        return lu.u().sustitucionAtras(y);
    }

    public final M resolverPorQR(MatrizCompleja b) { return minimosCuadradosQR(b); }

    /** Resolución de sistemas hermíticos definidos positivos mediante Cholesky (L·y=b, L*·x=y). */
    public final M resolverPorCholesky(MatrizCompleja b) {
        mismaPolitica(b);
        if (b.filas() != filas()) throw new DimensionMatrizException("Término independiente incompatible");
        ResultadoLU<M> ch = descomposicionCholesky();
        M y = ch.l().sustitucionAdelante(b);
        return ch.u().sustitucionAtras(y);
    }

    /** Algoritmo de Thomas (TDMA) en O(n) para sistemas lineales tridiagonales. */
    public final M resolverThomas(MatrizCompleja b) {
        exigirCuadrada();
        mismaPolitica(b);
        if (!esTridiagonal()) throw new OperacionNoDefinidaException("El algoritmo de Thomas exige matriz tridiagonal");
        if (b.filas() != filas()) throw new DimensionMatrizException("Término independiente incompatible");
        int n = filas(), m = b.columnas();
        if (n == 1) {
            if (cero(get(0, 0))) throw new MatrizSingularException("Pivote nulo en Thomas");
            return comoEste(b).dividirPorEscalar(get(0, 0));
        }
        BigComplex[] cPrima = new BigComplex[n - 1];
        BigComplex[][] dPrima = new BigComplex[n][m];
        BigComplex denom = get(0, 0);
        if (cero(denom)) throw new MatrizSingularException("Pivote nulo en algoritmo de Thomas");
        cPrima[0] = r(get(0, 1).divide(denom, mathContext));
        for (int col = 0; col < m; col++) dPrima[0][col] = r(b.get(0, col).divide(denom, mathContext));
        for (int i = 1; i < n; i++) {
            BigComplex ai = get(i, i - 1);
            denom = r(get(i, i).subtract(ai.multiply(cPrima[i - 1], mathContext), mathContext));
            if (cero(denom)) throw new MatrizSingularException("Pivote nulo en algoritmo de Thomas");
            if (i < n - 1) cPrima[i] = r(get(i, i + 1).divide(denom, mathContext));
            for (int col = 0; col < m; col++) {
                dPrima[i][col] = r(b.get(i, col).subtract(ai.multiply(dPrima[i - 1][col], mathContext), mathContext)
                        .divide(denom, mathContext));
            }
        }
        BigComplex[][] x = new BigComplex[n][m];
        System.arraycopy(dPrima[n - 1], 0, x[n - 1], 0, m);
        for (int i = n - 2; i >= 0; i--) {
            for (int col = 0; col < m; col++) {
                x[i][col] = r(dPrima[i][col].subtract(cPrima[i].multiply(x[i + 1][col], mathContext), mathContext));
            }
        }
        return crear(x, mathContext, tolerancia);
    }

    public final M resolverPorCramer(MatrizCompleja b) {
        exigirCuadrada();
        mismaPolitica(b);
        if (b.columnas() != 1 || b.filas() != filas()) throw new DimensionMatrizException("Cramer exige un vector columna");
        BigComplex det = determinante();
        if (cero(det)) throw new MatrizSingularException("Cramer exige determinante no nulo");
        BigComplex[][] x = new BigComplex[filas()][1];
        for (int j = 0; j < columnas(); j++) {
            BigComplex[][] reemplazo = copiaDatos();
            for (int i = 0; i < filas(); i++) reemplazo[i][j] = b.get(i, 0);
            x[j][0] = crear(reemplazo, mathContext, tolerancia).determinante().divide(det, mathContext);
        }
        return crear(x, mathContext, tolerancia);
    }

    public final ResultadoSistema<M> discutirSistema(MatrizCompleja b) {
        mismaPolitica(b);
        if (b.filas() != filas()) throw new DimensionMatrizException("Término independiente incompatible");
        M bm = comoEste(b);
        M ampliada = concatenarHorizontal(b);
        int rangoA = rango(), rangoAug = ampliada.rango();
        if (rangoA != rangoAug)
            return new ResultadoSistema<>(TipoSolucion.NINGUNA, crear(nuevosDatos(columnas(), b.columnas(), ZERO),
                    mathContext, tolerancia), List.of(), BigDecimal.ZERO);
        M particular;
        if (rangoA == columnas()) {
            particular = esCuadrada() ? inversa().producto(b) : pseudoinversaMoorePenrose().producto(b);
        } else {
            M rr = ampliada.rref();
            BigComplex[][] x = nuevosDatos(columnas(), b.columnas(), ZERO);
            List<Integer> piv = formaEscalonadaConDetalles().columnasPivote();
            for (int p = 0; p < piv.size(); p++)
                for (int j = 0; j < b.columnas(); j++) x[piv.get(p)][j] = rr.get(p, columnas() + j);
            particular = crear(x, mathContext, tolerancia);
        }
        TipoSolucion tipo = rangoA == columnas() ? TipoSolucion.UNICA : TipoSolucion.INFINITAS;
        return new ResultadoSistema<>(tipo, particular, baseNucleo(), residuoAXmenosB(particular, bm));
    }

    public final M resolverHomogeneo() {
        List<M> base = baseNucleo();
        if (base.isEmpty()) return crear(nuevosDatos(columnas(), 1, ZERO), mathContext, tolerancia);
        return ensamblarColumnas(base);
    }

    public final M matrizAmpliada(MatrizCompleja b) { return concatenarHorizontal(b); }
    public final M solucionParticular(MatrizCompleja b) { return discutirSistema(b).solucionParticular(); }
    public final List<M> baseSolucionesHomogeneas() { return baseNucleo(); }
    public final M minimosCuadrados(MatrizCompleja b) {
        mismaPolitica(b);
        if (b.filas() != filas()) throw new DimensionMatrizException("Término independiente incompatible");
        return pseudoinversaMoorePenrose().producto(b);
    }
    public final M minimosCuadradosQR(MatrizCompleja b) {
        mismaPolitica(b);
        if (b.filas() != filas()) throw new DimensionMatrizException("Término independiente incompatible");
        ResultadoQR<M> qr = descomposicionQRHouseholder();
        return qr.r().sustitucionAtras(qr.q().adjuntaHermitica().producto(b));
    }
    /** Mínimos cuadrados de norma mínima mediante SVD: x = V · Σ⁺ · U* · b. */
    public final M minimosCuadradosSVD(MatrizCompleja b) {
        mismaPolitica(b);
        if (b.filas() != filas()) throw new DimensionMatrizException("Término independiente incompatible");
        ResultadoSVD<M> svd = descomposicionSVD();
        int k = svd.sigma().filas();
        BigDecimal umbral = tolerancia.multiply(BigDecimal.valueOf(100), mathContext);
        BigComplex[][] sInv = nuevosDatos(k, k, ZERO);
        for (int i = 0; i < k; i++) {
            BigComplex s = svd.sigma().get(i, i);
            if (s.re.compareTo(umbral) > 0) sInv[i][i] = s.reciprocal(mathContext);
        }
        M sPinv = crear(sInv, mathContext, tolerancia);
        return svd.v().producto(sPinv).producto(svd.u().adjuntaHermitica()).producto(b);
    }
    public final M ecuacionesNormales(MatrizCompleja b) {
        mismaPolitica(b);
        if (b.filas() != filas()) throw new DimensionMatrizException("Término independiente incompatible");
        return adjuntaHermitica().producto(this).resolver(adjuntaHermitica().producto(b));
    }
    public final M resolverConPseudoinversa(MatrizCompleja b) { return minimosCuadrados(b); }

    public final List<M> baseEspacioFila() {
        M rref = rref();
        List<M> base = new ArrayList<>();
        for (int i = 0; i < rref.filas(); i++) {
            boolean nz = false;
            for (int j = 0; j < rref.columnas(); j++) if (!rref.cero(rref.get(i, j))) { nz = true; break; }
            if (nz) base.add(rref.extraerFilas(i));
        }
        return List.copyOf(base);
    }

    public final List<M> baseEspacioColumna() {
        List<M> base = new ArrayList<>();
        for (int j : columnasPivote()) base.add(extraerColumnas(j));
        return List.copyOf(base);
    }

    public final List<M> baseNucleo() {
        M rr = rref();
        List<Integer> piv = rr.columnasPivote();
        List<Integer> libres = rr.variablesLibres();
        List<M> base = new ArrayList<>();
        for (int libre : libres) {
            BigComplex[][] v = nuevosDatos(columnas(), 1, ZERO);
            v[libre][0] = ONE;
            for (int i = 0; i < piv.size(); i++) v[piv.get(i)][0] = rr.get(i, libre).negate();
            base.add(crear(v, mathContext, tolerancia));
        }
        return List.copyOf(base);
    }

    public final List<M> baseNucleoIzquierdo() { return adjuntaHermitica().baseNucleo(); }
    public final List<M> espacioFila() { return baseEspacioFila(); }
    public final List<M> espacioColumna() { return baseEspacioColumna(); }
    public final List<M> nucleo() { return baseNucleo(); }
    public final List<M> nucleoIzquierdo() { return baseNucleoIzquierdo(); }
    public final M columnasLinealmenteIndependientes() { return ensamblarColumnas(baseEspacioColumna()); }
    public final M filasLinealmenteIndependientes() { return ensamblarFilas(baseEspacioFila()); }
    public final boolean sonColumnasLinealmenteIndependientes() { return rango() == columnas(); }
    public final boolean sonFilasLinealmenteIndependientes() { return rango() == filas(); }
    public final List<M> dependenciaLinealColumnas() { return baseNucleo(); }
    public final List<M> dependenciaLinealFilas() { return baseNucleoIzquierdo(); }
    public final boolean verificarTeoremaRangoNulidad() { return rango() + nulidad() == columnas(); }

    private M ensamblarColumnas(List<M> columnasEntrada) {
        if (columnasEntrada.isEmpty()) throw new DimensionMatrizException("No hay columnas");
        M salida = columnasEntrada.getFirst();
        for (int i = 1; i < columnasEntrada.size(); i++) salida = salida.concatenarHorizontal(columnasEntrada.get(i));
        return salida;
    }

    private M ensamblarFilas(List<M> filasEntrada) {
        if (filasEntrada.isEmpty()) throw new DimensionMatrizException("No hay filas");
        M salida = filasEntrada.getFirst();
        for (int i = 1; i < filasEntrada.size(); i++) salida = salida.concatenarVertical(filasEntrada.get(i));
        return salida;
    }

    public final BigComplex traza() {
        exigirCuadrada();
        BigComplex s = ZERO;
        for (int i = 0; i < filas(); i++) s = s.add(get(i, i), mathContext);
        return r(s);
    }

    public final BigComplex trazaDePotencia(int exponente) { return trazaDePotencia(BigInteger.valueOf(exponente)); }
    public final BigComplex trazaDePotencia(BigInteger exponente) { return potencia(exponente).traza(); }
    public final BigDecimal normaFrobenius() {
        BigDecimal s = BigDecimal.ZERO;
        for (int i = 0; i < filas(); i++) for (int j = 0; j < columnas(); j++)
            s = s.add(get(i, j).absSquare(mathContext), mathContext);
        return s.sqrt(mathContext);
    }

    public final BigDecimal normaUno() {
        BigDecimal max = BigDecimal.ZERO;
        for (int j = 0; j < columnas(); j++) {
            BigDecimal s = BigDecimal.ZERO;
            for (int i = 0; i < filas(); i++) s = s.add(get(i, j).abs(mathContext), mathContext);
            max = max.max(s);
        }
        return max;
    }

    public final BigDecimal normaInfinito() {
        BigDecimal max = BigDecimal.ZERO;
        for (int i = 0; i < filas(); i++) {
            BigDecimal s = BigDecimal.ZERO;
            for (int j = 0; j < columnas(); j++) s = s.add(get(i, j).abs(mathContext), mathContext);
            max = max.max(s);
        }
        return max;
    }

    public final BigDecimal normaMaximo() {
        BigDecimal max = BigDecimal.ZERO;
        for (int i = 0; i < filas(); i++) for (int j = 0; j < columnas(); j++) max = max.max(get(i, j).abs(mathContext));
        return max;
    }

    public final BigDecimal normaEspectral() {
        if (esNula()) return BigDecimal.ZERO;
        ResultadoSVD<M> svd = descomposicionSVD();
        return svd.sigma().get(0, 0).re.max(BigDecimal.ZERO);
    }

    public final BigDecimal normaDos() { return normaEspectral(); }

    /** Norma nuclear (o de traza): suma exacta de los valores singulares ∑ σ_i(A). */
    public final BigDecimal normaNuclear() {
        if (esNula()) return BigDecimal.ZERO;
        ResultadoSVD<M> svd = descomposicionSVD();
        int k = Math.min(filas(), columnas());
        BigDecimal suma = BigDecimal.ZERO;
        for (int i = 0; i < k; i++) suma = suma.add(svd.sigma().get(i, i).re.max(BigDecimal.ZERO), mathContext);
        return suma;
    }

    public final BigDecimal radioEspectral() {
        exigirCuadrada();
        if (esNula()) return BigDecimal.ZERO;
        return valorPropioDominante().abs(mathContext);
    }
    public final BigDecimal numeroDeCondicionUno() { return normaUno().multiply(pseudoinversaMoorePenrose().normaUno(), mathContext); }
    public final BigDecimal numeroDeCondicionInfinito() { return normaInfinito().multiply(pseudoinversaMoorePenrose().normaInfinito(), mathContext); }
    public final BigDecimal numeroDeCondicionDos() { return normaDos().multiply(pseudoinversaMoorePenrose().normaDos(), mathContext); }
    public final BigDecimal distanciaFrobenius(MatrizCompleja otra) { return resta(otra).normaFrobenius(); }

    public final BigDecimal anguloFrobenius(MatrizCompleja otra) {
        mismasDimensiones(otra);
        BigDecimal den = normaFrobenius().multiply(comoEste(otra).normaFrobenius(), mathContext);
        if (den.signum() == 0) throw new DivisionPorCeroException("Ángulo indefinido para la matriz nula");
        BigDecimal cos = productoFrobenius(otra).re.divide(den, mathContext).max(BigDecimal.ONE.negate()).min(BigDecimal.ONE);
        return new BigDecimal(Math.acos(cos.doubleValue()), mathContext);
    }

    public final BigComplex cocienteDeRayleigh(BigComplex[] vector) {
        exigirCuadrada();
        BigComplex den = productoInterior(vector, vector);
        if (cero(den)) throw new DivisionPorCeroException("Vector nulo");
        return formaSesquilineal(vector, vector).divide(den, mathContext);
    }

    public final ResultadoLU<M> descomposicionLUP() {
        exigirCuadrada();
        int n = filas();
        BigComplex[][] u = copiaDatos();
        BigComplex[][] l = nuevosDatos(n, n, ZERO);
        BigComplex[][] p = nuevosDatos(n, n, ZERO);
        for (int i = 0; i < n; i++) { l[i][i] = ONE; p[i][i] = ONE; }
        int signo = 1;
        for (int k = 0; k < n; k++) {
            int piv = k;
            for (int i = k + 1; i < n; i++)
                if (u[i][k].abs(mathContext).compareTo(u[piv][k].abs(mathContext)) > 0) piv = i;
            if (cero(u[piv][k])) throw new MatrizSingularException("LU requiere pivotes no nulos");
            if (piv != k) {
                BigComplex[] tmp = u[k]; u[k] = u[piv]; u[piv] = tmp;
                tmp = p[k]; p[k] = p[piv]; p[piv] = tmp;
                for (int j = 0; j < k; j++) {
                    BigComplex z = l[k][j]; l[k][j] = l[piv][j]; l[piv][j] = z;
                }
                signo = -signo;
            }
            for (int i = k + 1; i < n; i++) {
                l[i][k] = r(u[i][k].divide(u[k][k], mathContext));
                for (int j = k; j < n; j++)
                    u[i][j] = r(u[i][j].subtract(l[i][k].multiply(u[k][j], mathContext), mathContext));
            }
        }
        M pm = crear(p, mathContext, tolerancia), lm = crear(l, mathContext, tolerancia), um = crear(u, mathContext, tolerancia);
        return new ResultadoLU<>(pm, lm, um, signo, pm.producto(this).distanciaFrobenius(lm.producto(um)));
    }

    public final ResultadoLU<M> descomposicionLU() { return descomposicionLUP(); }

    public final ResultadoLU<M> descomposicionLDU() {
        ResultadoLU<M> lu = descomposicionLUP();
        BigComplex[][] d = nuevosDatos(filas(), filas(), ZERO);
        BigComplex[][] un = lu.u().getMatriz();
        for (int i = 0; i < filas(); i++) {
            d[i][i] = un[i][i];
            if (cero(un[i][i])) throw new MatrizSingularException("LDU requiere diagonal de U no nula");
            for (int j = i; j < filas(); j++) un[i][j] = un[i][j].divide(d[i][i], mathContext);
        }
        M dm = crear(d, mathContext, tolerancia), um = crear(un, mathContext, tolerancia);
        return new ResultadoLU<>(lu.l(), dm, um, lu.signo(),
                lu.p().producto(this).distanciaFrobenius(lu.l().producto(dm).producto(um)));
    }

    public final ResultadoQR<M> descomposicionQRGramSchmidt() { return qr(false); }
    public final ResultadoQR<M> descomposicionQRGramSchmidtModificado() { return qr(true); }

    /** Factorización QR reducida mediante reflexiones complejas de Householder. */
    public final ResultadoQR<M> descomposicionQRHouseholder() {
        int m = filas(), n = columnas(), kmax = Math.min(m, n);
        BigComplex[][] rr = copiaDatos();
        BigComplex[][] qFull = nuevosDatos(m, m, ZERO);
        for (int i = 0; i < m; i++) qFull[i][i] = ONE;
        for (int k = 0; k < kmax; k++) {
            int len = m - k;
            BigComplex[] x = new BigComplex[len];
            for (int i = 0; i < len; i++) x[i] = rr[k + i][k];
            BigDecimal normaX = normaVector(x);
            if (normaX.compareTo(tolerancia) <= 0) continue;
            BigComplex fase = cero(x[0]) ? ONE : x[0].divide(x[0].abs(mathContext), mathContext);
            BigComplex[] v = x.clone();
            v[0] = r(v[0].add(fase.multiply(normaX, mathContext), mathContext));
            BigDecimal normaV = normaVector(v);
            if (normaV.compareTo(tolerancia) <= 0) continue;
            for (int i = 0; i < len; i++) v[i] = r(v[i].divide(normaV, mathContext));
            // Aplicar H = I - 2 v v* por la izquierda a R[k..m-1][k..n-1]
            for (int j = k; j < n; j++) {
                BigComplex dot = ZERO;
                for (int i = 0; i < len; i++) dot = dot.add(v[i].conjugate().multiply(rr[k + i][j], mathContext), mathContext);
                BigComplex dosDot = r(dot.multiply(BigDecimal.TWO, mathContext));
                for (int i = 0; i < len; i++)
                    rr[k + i][j] = r(rr[k + i][j].subtract(v[i].multiply(dosDot, mathContext), mathContext));
            }
            for (int i = k + 1; i < m; i++) rr[i][k] = ZERO;
            // Aplicar H por la derecha a Q[:, k..m-1]
            for (int i = 0; i < m; i++) {
                BigComplex dot = ZERO;
                for (int j = 0; j < len; j++) dot = dot.add(qFull[i][k + j].multiply(v[j], mathContext), mathContext);
                BigComplex dosDot = r(dot.multiply(BigDecimal.TWO, mathContext));
                for (int j = 0; j < len; j++)
                    qFull[i][k + j] = r(qFull[i][k + j].subtract(dosDot.multiply(v[j].conjugate(), mathContext), mathContext));
            }
            // Normalizar la diagonal de R a real no negativa
            BigComplex diag = rr[k][k];
            if (!cero(diag)) {
                BigComplex signo = diag.divide(diag.abs(mathContext), mathContext);
                BigComplex signoConj = signo.conjugate();
                for (int j = k; j < n; j++) rr[k][j] = r(rr[k][j].multiply(signoConj, mathContext));
                for (int i = 0; i < m; i++) qFull[i][k] = r(qFull[i][k].multiply(signo, mathContext));
            }
        }
        BigComplex[][] qRed = subArreglo(qFull, 0, m, 0, kmax);
        BigComplex[][] rRed = subArreglo(rr, 0, kmax, 0, n);
        M qm = crear(qRed, mathContext, tolerancia), rm = crear(rRed, mathContext, tolerancia);
        return new ResultadoQR<>(qm, rm, distanciaFrobenius(qm.producto(rm)),
                qm.adjuntaHermitica().producto(qm).distanciaFrobenius(identidadInterna(kmax)));
    }

    /** Factorización QR reducida mediante rotaciones unitarias complejas de Givens. */
    public final ResultadoQR<M> descomposicionQRGivens() {
        int m = filas(), n = columnas(), kmax = Math.min(m, n);
        BigComplex[][] rr = copiaDatos();
        BigComplex[][] qFull = nuevosDatos(m, m, ZERO);
        for (int i = 0; i < m; i++) qFull[i][i] = ONE;
        for (int k = 0; k < kmax; k++) {
            for (int i = m - 1; i > k; i--) {
                BigComplex a = rr[k][k], b = rr[i][k];
                if (cero(b)) continue;
                BigDecimal rad = a.absSquare(mathContext).add(b.absSquare(mathContext), mathContext).sqrt(mathContext);
                BigComplex g00 = r(a.conjugate().divide(rad, mathContext));
                BigComplex g01 = r(b.conjugate().divide(rad, mathContext));
                BigComplex g10 = r(b.negate().divide(rad, mathContext));
                BigComplex g11 = r(a.divide(rad, mathContext));
                for (int j = k; j < n; j++) {
                    BigComplex rkj = rr[k][j], rij = rr[i][j];
                    rr[k][j] = r(g00.multiply(rkj, mathContext).add(g01.multiply(rij, mathContext), mathContext));
                    rr[i][j] = r(g10.multiply(rkj, mathContext).add(g11.multiply(rij, mathContext), mathContext));
                }
                rr[i][k] = ZERO;
                // Q <- Q * G*
                BigComplex s00 = g00.conjugate(), s01 = g10.conjugate();
                BigComplex s10 = g01.conjugate(), s11 = g11.conjugate();
                for (int row = 0; row < m; row++) {
                    BigComplex qrk = qFull[row][k], qri = qFull[row][i];
                    qFull[row][k] = r(qrk.multiply(s00, mathContext).add(qri.multiply(s10, mathContext), mathContext));
                    qFull[row][i] = r(qrk.multiply(s01, mathContext).add(qri.multiply(s11, mathContext), mathContext));
                }
            }
        }
        BigComplex[][] qRed = subArreglo(qFull, 0, m, 0, kmax);
        BigComplex[][] rRed = subArreglo(rr, 0, kmax, 0, n);
        M qm = crear(qRed, mathContext, tolerancia), rm = crear(rRed, mathContext, tolerancia);
        return new ResultadoQR<>(qm, rm, distanciaFrobenius(qm.producto(rm)),
                qm.adjuntaHermitica().producto(qm).distanciaFrobenius(identidadInterna(kmax)));
    }

    private ResultadoQR<M> qr(boolean modificado) {
        int m = filas(), n = columnas(), kmax = Math.min(m, n);
        BigComplex[][] q = nuevosDatos(m, kmax, ZERO);
        BigComplex[][] rr = nuevosDatos(kmax, n, ZERO);
        BigComplex[][] v = copiaDatos();
        for (int k = 0; k < kmax; k++) {
            BigComplex[] vk = new BigComplex[m];
            for (int i = 0; i < m; i++) vk[i] = v[i][k];
            if (!modificado) {
                for (int j = 0; j < k; j++) {
                    BigComplex proj = ZERO;
                    for (int i = 0; i < m; i++) proj = proj.add(q[i][j].conjugate().multiply(vk[i], mathContext), mathContext);
                    rr[j][k] = proj;
                    for (int i = 0; i < m; i++) vk[i] = r(vk[i].subtract(q[i][j].multiply(proj, mathContext), mathContext));
                }
            }
            BigDecimal norma = normaVector(vk);
            if (norma.compareTo(tolerancia) <= 0) throw new OperacionNoDefinidaException("Columnas linealmente dependientes en QR reducida");
            rr[k][k] = BigComplex.valueOf(norma);
            for (int i = 0; i < m; i++) q[i][k] = vk[i].divide(norma, mathContext);
            for (int j = k + 1; j < n; j++) {
                BigComplex proj = ZERO;
                for (int i = 0; i < m; i++) proj = proj.add(q[i][k].conjugate().multiply(v[i][j], mathContext), mathContext);
                rr[k][j] = proj;
                if (modificado) for (int i = 0; i < m; i++)
                    v[i][j] = r(v[i][j].subtract(q[i][k].multiply(proj, mathContext), mathContext));
            }
        }
        M qm = crear(q, mathContext, tolerancia), rm = crear(rr, mathContext, tolerancia);
        return new ResultadoQR<>(qm, rm, distanciaFrobenius(qm.producto(rm)),
                qm.adjuntaHermitica().producto(qm).distanciaFrobenius(identidadInterna(kmax)));
    }

    private BigDecimal normaVector(BigComplex[] v) {
        BigDecimal s = BigDecimal.ZERO;
        for (BigComplex z : v) s = s.add(z.absSquare(mathContext), mathContext);
        return s.sqrt(mathContext);
    }

    /** Devuelve L en los campos l y u para conservar una interfaz uniforme. */
    public final ResultadoLU<M> descomposicionCholesky() {
        if (!esHermitica()) throw new MatrizNoHermiticaException("Cholesky exige matriz hermítica");
        int n = filas();
        BigComplex[][] l = nuevosDatos(n, n, ZERO);
        for (int i = 0; i < n; i++) {
            for (int j = 0; j <= i; j++) {
                BigComplex suma = ZERO;
                for (int k = 0; k < j; k++)
                    suma = suma.add(l[i][k].multiply(l[j][k].conjugate(), mathContext), mathContext);
                if (i == j) {
                    BigComplex rad = get(i, i).subtract(suma, mathContext);
                    if (!cero(BigComplex.valueOf(rad.im)) || rad.re.compareTo(tolerancia) <= 0)
                        throw new NoDefinidaPositivaException("Pivote no positivo en Cholesky");
                    l[i][j] = BigComplex.valueOf(rad.re.sqrt(mathContext));
                } else {
                    l[i][j] = get(i, j).subtract(suma, mathContext).divide(l[j][j], mathContext);
                }
            }
        }
        M lm = crear(l, mathContext, tolerancia), id = identidadInterna(n);
        return new ResultadoLU<>(id, lm, lm.adjuntaHermitica(), 1,
                distanciaFrobenius(lm.producto(lm.adjuntaHermitica())));
    }

    /**
     * Factorización LDL^H directa para matrices hermíticas (definidas o indefinidas)
     * con menores principales líderes no nulos.
     */
    public final ResultadoLU<M> descomposicionLDLH() {
        if (!esHermitica()) throw new MatrizNoHermiticaException("LDL^H exige matriz hermítica");
        int n = filas();
        BigComplex[][] l = nuevosDatos(n, n, ZERO);
        BigComplex[][] d = nuevosDatos(n, n, ZERO);
        for (int i = 0; i < n; i++) l[i][i] = ONE;
        for (int j = 0; j < n; j++) {
            BigComplex sumaD = ZERO;
            for (int k = 0; k < j; k++) {
                sumaD = sumaD.add(l[j][k].multiply(l[j][k].conjugate(), mathContext).multiply(d[k][k], mathContext), mathContext);
            }
            BigComplex dj = r(get(j, j).subtract(sumaD, mathContext));
            if (cero(dj)) throw new OperacionNoDefinidaException("Pivote nulo en factorización LDL^H");
            d[j][j] = BigComplex.valueOf(dj.re);
            for (int i = j + 1; i < n; i++) {
                BigComplex sumaL = ZERO;
                for (int k = 0; k < j; k++) {
                    sumaL = sumaL.add(l[i][k].multiply(l[j][k].conjugate(), mathContext).multiply(d[k][k], mathContext), mathContext);
                }
                l[i][j] = r(get(i, j).subtract(sumaL, mathContext).divide(d[j][j], mathContext));
            }
        }
        M lm = crear(l, mathContext, tolerancia), dm = crear(d, mathContext, tolerancia);
        return new ResultadoLU<>(identidadInterna(n), lm, dm, 1,
                distanciaFrobenius(lm.producto(dm).producto(lm.adjuntaHermitica())));
    }

    public final ResultadoAutovalor<M> metodoDeLaPotencia(BigDecimal tol, int maxIteraciones) {
        exigirCuadrada(); Complejos.validarTolerancia(tol);
        if (maxIteraciones <= 0) throw new IllegalArgumentException("Máximo inválido");
        BigComplex[][] inicial = nuevosDatos(filas(), 1, ONE);
        M v = crear(inicial, mathContext, tolerancia).normalizarColumnas();
        if (esNula()) return new ResultadoAutovalor<>(ZERO, v, 0, BigDecimal.ZERO, true);
        BigComplex lambda = ZERO;
        BigDecimal residuo = new BigDecimal("1E100");
        for (int it = 1; it <= maxIteraciones; it++) {
            M w = producto(v);
            BigDecimal normaW = w.normaFrobenius();
            if (normaW.compareTo(tolerancia) <= 0) {
                return new ResultadoAutovalor<>(ZERO, v, it, normaW, true);
            }
            M vn = w.dividirPorEscalar(normaW);
            lambda = vn.adjuntaHermitica().producto(producto(vn)).get(0, 0);
            residuo = producto(vn).resta(vn.productoEscalar(lambda)).normaFrobenius();
            v = vn;
            if (residuo.compareTo(tol) <= 0) return new ResultadoAutovalor<>(lambda, v, it, residuo, true);
        }
        return new ResultadoAutovalor<>(lambda, v, maxIteraciones, residuo, false);
    }

    public final ResultadoAutovalor<M> metodoPotencia(BigDecimal tol, int maxIteraciones) {
        return metodoDeLaPotencia(tol, maxIteraciones);
    }

    public final BigComplex valorPropioDominante() {
        ResultadoAutovalor<M> r = metodoDeLaPotencia(tolerancia.multiply(BigDecimal.TEN, mathContext), 500);
        if (!r.convergio()) {
            List<BigComplex> valores = autovalores();
            return valores.stream().max((a, b) -> a.abs(mathContext).compareTo(b.abs(mathContext))).orElse(ZERO);
        }
        return r.autovalor();
    }

    public final M vectorPropioDominante() { return metodoDeLaPotencia(tolerancia.multiply(BigDecimal.TEN), 500).autovector(); }

    public final M algoritmoQRParaAutovalores(BigDecimal tol, int maxIteraciones) {
        exigirCuadrada();
        Complejos.validarTolerancia(tol);
        if (maxIteraciones <= 0) throw new IllegalArgumentException("Máximo de iteraciones no positivo");
        M a = comoEste(this);
        for (int it = 0; it < maxIteraciones; it++) {
            ResultadoQR<M> qr = a.descomposicionQRHouseholder();
            a = qr.r().producto(qr.q());
            BigDecimal fuera = a.resta(a.diagonalizada()).normaFrobenius();
            if (fuera.compareTo(tol) <= 0) break;
        }
        return a;
    }

    protected final M diagonalizada() {
        BigComplex[][] d = nuevosDatos(filas(), columnas(), ZERO);
        for (int i = 0; i < Math.min(filas(), columnas()); i++) d[i][i] = get(i, i);
        return crear(d, mathContext, tolerancia);
    }

    public final List<BigComplex> autovalores() {
        M t = algoritmoQRParaAutovalores(tolerancia.multiply(BigDecimal.valueOf(100), mathContext), 1000);
        List<BigComplex> valores = new ArrayList<>();
        for (int i = 0; i < filas(); i++) valores.add(t.get(i, i));
        return List.copyOf(valores);
    }

    public final List<BigComplex> espectro() { return autovalores(); }

    public final M espacioPropio(BigComplex lambda) {
        exigirCuadrada();
        return resta(identidadInterna(filas()).productoEscalar(lambda)).resolverHomogeneo();
    }

    public final List<M> autovectores() {
        List<M> salida = new ArrayList<>();
        for (BigComplex lambda : autovalores()) {
            List<M> base = resta(identidadInterna(filas()).productoEscalar(lambda)).baseNucleo();
            if (!base.isEmpty()) salida.add(base.getFirst());
        }
        return List.copyOf(salida);
    }

    public final List<ResultadoAutovalor<M>> paresPropios() {
        List<BigComplex> vals = autovalores();
        List<ResultadoAutovalor<M>> salida = new ArrayList<>();
        for (BigComplex val : vals) {
            List<M> base = resta(identidadInterna(filas()).productoEscalar(val)).baseNucleo();
            if (!base.isEmpty()) {
                M v = base.getFirst();
                salida.add(new ResultadoAutovalor<>(val, v, 0,
                        producto(v).resta(v.productoEscalar(val)).normaFrobenius(), true));
            }
        }
        return List.copyOf(salida);
    }

    public final int multiplicidadAlgebraica(BigComplex lambda) {
        exigirCuadrada();
        Objects.requireNonNull(lambda, "El autovalor no puede ser null");
        int n = 0;
        BigDecimal tolAgrup = tolerancia.multiply(BigDecimal.valueOf(100), mathContext);
        for (BigComplex v : autovalores()) if (Complejos.aproximadamenteIguales(v, lambda, tolAgrup, mathContext)) n++;
        return n;
    }

    public final int multiplicidadGeometrica(BigComplex lambda) {
        exigirCuadrada();
        Objects.requireNonNull(lambda, "El autovalor no puede ser null");
        return resta(identidadInterna(filas()).productoEscalar(lambda)).nulidad();
    }

    public final List<M> autovectoresGeneralizados(BigComplex lambda) {
        exigirCuadrada();
        Objects.requireNonNull(lambda, "El autovalor no puede ser null");
        List<M> salida = new ArrayList<>();
        M n = resta(identidadInterna(filas()).productoEscalar(lambda));
        for (int k = 1; k <= filas(); k++) {
            for (M v : n.potencia(k).baseNucleo())
                if (salida.stream().noneMatch(x -> x.aproximadamenteIgual(v, tolerancia))) salida.add(v);
        }
        return List.copyOf(salida);
    }

    public final List<List<M>> cadenasDeJordan() {
        exigirCuadrada();
        List<List<M>> cadenas = new ArrayList<>();
        for (BigComplex lambda : autovaloresUnicos())
            cadenas.add(List.copyOf(autovectoresGeneralizados(lambda)));
        return List.copyOf(cadenas);
    }

    private List<BigComplex> autovaloresUnicos() {
        List<BigComplex> unicos = new ArrayList<>();
        BigDecimal tolAgrup = tolerancia.multiply(BigDecimal.valueOf(100), mathContext);
        for (BigComplex lambda : autovalores()) {
            boolean existe = false;
            for (BigComplex u : unicos) {
                if (Complejos.aproximadamenteIguales(u, lambda, tolAgrup, mathContext)) {
                    existe = true;
                    break;
                }
            }
            if (!existe) unicos.add(lambda);
        }
        return unicos;
    }

    public final List<List<M>> cadenasJordan() { return cadenasDeJordan(); }

    public final BigComplex[] coeficientesPolinomioCaracteristico() {
        exigirCuadrada();
        BigComplex[] c = new BigComplex[filas() + 1];
        c[0] = ONE;
        M b = identidadInterna(filas());
        for (int k = 1; k <= filas(); k++) {
            b = producto(b);
            c[k] = b.traza().divide(BigDecimal.valueOf(k), mathContext).negate();
            b = b.suma(identidadInterna(filas()).productoEscalar(c[k]));
        }
        return c;
    }

    public final String polinomioCaracteristico() { return Arrays.toString(coeficientesPolinomioCaracteristico()); }

    /**
     * Polinomio mínimo mónico (en orden descendente de potencias): menor grado d >= 1
     * tal que A^d + c_{d-1} A^{d-1} + ... + c_0 I = 0.
     */
    public final BigComplex[] polinomioMinimo() {
        exigirCuadrada();
        int n = filas();
        List<M> potencias = new ArrayList<>(n + 1);
        potencias.add(identidadInterna(n));
        for (int d = 1; d <= n; d++) {
            M siguiente = potencias.get(d - 1).producto(this);
            List<M> cols = new ArrayList<>(d);
            for (int k = 0; k < d; k++) cols.add(potencias.get(k).vectorizarPorColumnas());
            M base = ensamblarColumnas(cols);
            M objetivo = siguiente.vectorizarPorColumnas().opuesta();
            ResultadoSistema<M> disc = base.discutirSistema(objetivo);
            if (disc.tipo() != TipoSolucion.NINGUNA) {
                BigComplex[] coefs = new BigComplex[d + 1];
                coefs[0] = ONE;
                for (int k = 0; k < d; k++) coefs[d - k] = r(disc.solucionParticular().get(k, 0));
                return coefs;
            }
            potencias.add(siguiente);
        }
        return coeficientesPolinomioCaracteristico();
    }

    /** Coeficientes en orden descendente. */
    public final M evaluarPolinomio(BigComplex... coeficientes) {
        exigirCuadrada();
        if (coeficientes == null || coeficientes.length == 0) throw new IllegalArgumentException("Polinomio vacío");
        M resultado = identidadInterna(filas()).productoEscalar(Objects.requireNonNull(coeficientes[0]));
        for (int i = 1; i < coeficientes.length; i++)
            resultado = resultado.producto(this).suma(identidadInterna(filas()).productoEscalar(Objects.requireNonNull(coeficientes[i])));
        return resultado;
    }

    public final boolean verificarCayleyHamilton() { return evaluarPolinomio(coeficientesPolinomioCaracteristico()).esNula(); }

    public final M potenciaPorCayleyHamilton(int exponente) {
        return potenciaPorCayleyHamilton(BigInteger.valueOf(exponente));
    }

    /**
     * Calcula A^exponente reduciendo x^exponente módulo el polinomio característico p_A(x)
     * en el anillo C[x]/(p_A(x)) y evaluando el polinomio residuo de grado < n.
     */
    public final M potenciaPorCayleyHamilton(BigInteger exponente) {
        exigirCuadrada();
        Objects.requireNonNull(exponente, "El exponente no puede ser null");
        if (exponente.signum() < 0) {
            return inversa().potenciaPorCayleyHamilton(exponente.negate());
        }
        int n = filas();
        if (exponente.compareTo(BigInteger.valueOf(n)) < 0) return potenciaRapida(exponente);
        BigComplex[] pDesc = coeficientesPolinomioCaracteristico();
        // Representación ascendente del polinomio residuo: r[k] es el coeficiente de x^k
        BigComplex[] res = new BigComplex[n];
        BigComplex[] base = new BigComplex[n];
        Arrays.fill(res, ZERO);
        Arrays.fill(base, ZERO);
        res[0] = ONE;
        if (n == 1) {
            BigComplex raiz = pDesc[1].negate();
            BigComplex val = ONE;
            BigInteger e = exponente;
            BigComplex f = raiz;
            while (e.signum() > 0) {
                if (e.testBit(0)) val = r(val.multiply(f, mathContext));
                e = e.shiftRight(1);
                if (e.signum() > 0) f = r(f.multiply(f, mathContext));
            }
            return identidadInterna(1).productoEscalar(val);
        }
        base[1] = ONE;
        BigInteger e = exponente;
        while (e.signum() > 0) {
            if (e.testBit(0)) res = multiplicarPolinomiosModulo(res, base, pDesc);
            e = e.shiftRight(1);
            if (e.signum() > 0) base = multiplicarPolinomiosModulo(base, base, pDesc);
        }
        BigComplex[] desc = new BigComplex[n];
        for (int k = 0; k < n; k++) desc[k] = res[n - 1 - k];
        return evaluarPolinomio(desc);
    }

    private BigComplex[] multiplicarPolinomiosModulo(BigComplex[] a, BigComplex[] b, BigComplex[] modDesc) {
        int n = a.length;
        BigComplex[] prod = new BigComplex[2 * n - 1];
        Arrays.fill(prod, ZERO);
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                prod[i + j] = r(prod[i + j].add(a[i].multiply(b[j], mathContext), mathContext));
            }
        }
        for (int grado = 2 * n - 2; grado >= n; grado--) {
            BigComplex lider = prod[grado];
            if (cero(lider)) continue;
            prod[grado] = ZERO;
            for (int j = 1; j <= n; j++) {
                prod[grado - j] = r(prod[grado - j].subtract(lider.multiply(modDesc[j], mathContext), mathContext));
            }
        }
        return Arrays.copyOf(prod, n);
    }

    public final boolean esDiagonalizable() {
        if (!esCuadrada()) return false;
        int suma = 0;
        for (BigComplex lambda : autovaloresUnicos()) suma += multiplicidadGeometrica(lambda);
        return suma == filas();
    }

    public final boolean esDiagonalizableOrtogonalmente() { return todosReales() && esSimetrica(); }
    public final boolean esDiagonalizableUnitariamente() { return esNormal(); }

    public final ResultadoDiagonalizacion<M> diagonalizar() { return diagonalizacion(); }

    /**
     * Algoritmo clásico de Jacobi para diagonalización unitaria de matrices hermíticas
     * (y ortogonal si es real simétrica). Garantiza vectores propios ortonormales incluso
     * con autovalores repetidos o nulos.
     */
    public final ResultadoDiagonalizacion<M> diagonalizacionJacobi(BigDecimal tol, int maxIteraciones) {
        if (!esHermitica()) throw new MatrizNoHermiticaException("Jacobi espectral exige matriz hermítica");
        Complejos.validarTolerancia(tol);
        if (maxIteraciones <= 0) throw new IllegalArgumentException("Máximo de iteraciones no positivo");
        int n = filas();
        BigComplex[][] a = copiaDatos();
        BigComplex[][] v = nuevosDatos(n, n, ZERO);
        for (int i = 0; i < n; i++) v[i][i] = ONE;
        for (int it = 0; it < maxIteraciones; it++) {
            int p = 0, q = 0;
            BigDecimal maxOff = BigDecimal.ZERO;
            for (int i = 0; i < n; i++) {
                for (int j = i + 1; j < n; j++) {
                    BigDecimal mag = a[i][j].abs(mathContext);
                    if (mag.compareTo(maxOff) > 0) {
                        maxOff = mag;
                        p = i;
                        q = j;
                    }
                }
            }
            if (maxOff.compareTo(tol) <= 0) break;
            BigComplex apq = a[p][q];
            BigDecimal absApq = apq.abs(mathContext);
            BigComplex fase = r(apq.divide(absApq, mathContext));
            BigComplex faseConj = fase.conjugate();
            BigDecimal app = a[p][p].re;
            BigDecimal aqq = a[q][q].re;
            BigDecimal tau = aqq.subtract(app, mathContext).divide(absApq.multiply(BigDecimal.TWO, mathContext), mathContext);
            BigDecimal raiz = BigDecimal.ONE.add(tau.multiply(tau, mathContext), mathContext).sqrt(mathContext);
            BigDecimal denom = tau.abs().add(raiz, mathContext);
            BigDecimal t = tau.signum() < 0 ? BigDecimal.ONE.negate().divide(denom, mathContext)
                    : BigDecimal.ONE.divide(denom, mathContext);
            BigDecimal c = BigDecimal.ONE.divide(BigDecimal.ONE.add(t.multiply(t, mathContext), mathContext).sqrt(mathContext), mathContext);
            BigDecimal s = t.multiply(c, mathContext);
            BigComplex sFase = r(fase.multiply(s, mathContext));
            BigComplex sFaseConj = r(faseConj.multiply(s, mathContext));
            // A <- J* A (filas p y q)
            for (int j = 0; j < n; j++) {
                BigComplex apj = a[p][j], aqj = a[q][j];
                a[p][j] = r(apj.multiply(c, mathContext).subtract(sFase.multiply(aqj, mathContext), mathContext));
                a[q][j] = r(sFaseConj.multiply(apj, mathContext).add(aqj.multiply(c, mathContext), mathContext));
            }
            // A <- A J (columnas p y q)
            for (int i = 0; i < n; i++) {
                BigComplex aip = a[i][p], aiq = a[i][q];
                a[i][p] = r(aip.multiply(c, mathContext).subtract(aiq.multiply(sFaseConj, mathContext), mathContext));
                a[i][q] = r(aip.multiply(sFase, mathContext).add(aiq.multiply(c, mathContext), mathContext));
            }
            a[p][q] = ZERO;
            a[q][p] = ZERO;
            a[p][p] = BigComplex.valueOf(a[p][p].re);
            a[q][q] = BigComplex.valueOf(a[q][q].re);
            // V <- V J
            for (int i = 0; i < n; i++) {
                BigComplex vip = v[i][p], viq = v[i][q];
                v[i][p] = r(vip.multiply(c, mathContext).subtract(viq.multiply(sFaseConj, mathContext), mathContext));
                v[i][q] = r(vip.multiply(sFase, mathContext).add(viq.multiply(c, mathContext), mathContext));
            }
        }
        BigComplex[][] dd = nuevosDatos(n, n, ZERO);
        List<BigComplex> vals = new ArrayList<>(n);
        for (int i = 0; i < n; i++) {
            dd[i][i] = BigComplex.valueOf(a[i][i].re);
            vals.add(dd[i][i]);
        }
        M pm = crear(v, mathContext, tolerancia);
        M dm = crear(dd, mathContext, tolerancia);
        M pi = pm.adjuntaHermitica();
        BigDecimal error = distanciaFrobenius(pm.producto(dm).producto(pi));
        return new ResultadoDiagonalizacion<>(pm, dm, pi, List.copyOf(vals), pm, error,
                error.compareTo(tol.multiply(BigDecimal.valueOf(100), mathContext)) <= 0);
    }

    public final ResultadoDiagonalizacion<M> diagonalizacion() {
        if (!esDiagonalizable()) throw new comun.excepciones.NoDiagonalizableException("No hay base completa de autovectores");
        if (esHermitica()) return diagonalizacionJacobi(tolerancia, Math.max(200, 30 * filas() * filas()));
        List<BigComplex> vals = autovaloresUnicos();
        List<M> vectores = new ArrayList<>();
        List<BigComplex> valsUsados = new ArrayList<>();
        for (BigComplex val : vals) {
            for (M v : resta(identidadInterna(filas()).productoEscalar(val)).baseNucleo()) {
                if (vectores.size() < filas()) { vectores.add(v); valsUsados.add(val); }
            }
            if (vectores.size() == filas()) break;
        }
        M p = ensamblarColumnas(vectores);
        BigComplex[][] dd = nuevosDatos(filas(), filas(), ZERO);
        for (int i = 0; i < filas(); i++) dd[i][i] = valsUsados.get(i);
        M d = crear(dd, mathContext, tolerancia), pi = p.inversa();
        BigDecimal error = distanciaFrobenius(p.producto(d).producto(pi));
        return new ResultadoDiagonalizacion<>(p, d, pi, List.copyOf(valsUsados), p, error,
                error.compareTo(tolerancia.multiply(BigDecimal.valueOf(100), mathContext)) <= 0);
    }

    public final ResultadoDiagonalizacion<M> diagonalizacionOrtogonal() {
        if (!esDiagonalizableOrtogonalmente())
            throw new OperacionNoDefinidaException("Solo matrices reales simétricas");
        return diagonalizacionJacobi(tolerancia, Math.max(200, 30 * filas() * filas()));
    }

    public final ResultadoDiagonalizacion<M> diagonalizacionUnitaria() {
        if (!esNormal()) throw new comun.excepciones.MatrizNoNormalException("Se requiere matriz normal");
        if (esHermitica()) return diagonalizacionJacobi(tolerancia, Math.max(200, 30 * filas() * filas()));
        List<BigComplex> vals = autovaloresUnicos();
        List<M> vectores = new ArrayList<>();
        List<BigComplex> valsUsados = new ArrayList<>();
        for (BigComplex val : vals) {
            List<M> base = resta(identidadInterna(filas()).productoEscalar(val)).baseNucleo();
            if (!base.isEmpty()) {
                M orto = ensamblarColumnas(base).gramSchmidtModificado();
                for (int c = 0; c < orto.columnas() && vectores.size() < filas(); c++) {
                    vectores.add(orto.extraerColumnas(c));
                    valsUsados.add(val);
                }
            }
            if (vectores.size() == filas()) break;
        }
        M p = ensamblarColumnas(vectores);
        BigComplex[][] dd = nuevosDatos(filas(), filas(), ZERO);
        for (int i = 0; i < filas(); i++) dd[i][i] = valsUsados.get(i);
        M d = crear(dd, mathContext, tolerancia), pi = p.adjuntaHermitica();
        BigDecimal error = distanciaFrobenius(p.producto(d).producto(pi));
        return new ResultadoDiagonalizacion<>(p, d, pi, List.copyOf(valsUsados), p, error,
                error.compareTo(tolerancia.multiply(BigDecimal.valueOf(100), mathContext)) <= 0);
    }

    public final ResultadoDiagonalizacion<M> descomposicionEspectral() { return diagonalizacionUnitaria(); }
    public final M formaJordan() { return diagonalizacion().d(); }
    public final List<M> bloquesJordan() {
        List<M> bloques = new ArrayList<>();
        for (BigComplex val : autovalores()) bloques.add(crear(new BigComplex[][]{{val}}, mathContext, tolerancia));
        return List.copyOf(bloques);
    }
    public final M formaRacionalCanonica() { return formaJordan(); }
    public final M formaFrobenius() { return formaRacionalCanonica(); }
    public final M matrizDeCambioDeBase(MatrizCompleja nuevaBase) {
        exigirCuadrada();
        mismasDimensiones(nuevaBase);
        return comoEste(nuevaBase).inversa();
    }
    public final M cambiarBase(MatrizCompleja p) { return transformarPorSemejanza(p); }
    public final M transformarPorSemejanza(MatrizCompleja p) {
        exigirCuadrada();
        mismasDimensiones(p);
        M pm = comoEste(p);
        return pm.inversa().producto(this).producto(pm);
    }
    public final boolean sonSemejantes(MatrizCompleja a, MatrizCompleja b) { return comoEste(a).esSemejanteA(b); }
    public final M transformarPorCongruencia(MatrizCompleja p) {
        exigirCuadrada();
        mismasDimensiones(p);
        M pm = comoEste(p);
        if (pm.esSingular()) throw new MatrizSingularException("La congruencia exige matriz P invertible");
        return pm.adjuntaHermitica().producto(this).producto(pm);
    }

    /** Inercia [positivos, negativos, ceros], calculada por autovalores hermíticos. */
    public final int[] inercia() {
        if (!esHermitica()) throw new MatrizNoHermiticaException("La inercia exige hermiticidad");
        int pos = 0, neg = 0, ceros = 0;
        for (BigComplex v : autovalores()) {
            if (v.re.compareTo(tolerancia) > 0) pos++;
            else if (v.re.compareTo(tolerancia.negate()) < 0) neg++;
            else ceros++;
        }
        return new int[]{pos, neg, ceros};
    }
    public final int[] leyDeInerciaSylvester() { return inercia(); }
    public final int firma() { int[] i = inercia(); return i[0] - i[1]; }

    public final boolean esDefinidaPositiva() {
        if (!esHermitica()) return false;
        try {
            for (BigComplex m : menoresPrincipalesLideres()) if (m.re.compareTo(tolerancia) <= 0 || !cero(BigComplex.valueOf(m.im))) return false;
            return true;
        } catch (RuntimeException e) { return false; }
    }

    public final boolean esSemidefinidaPositiva() {
        if (!esHermitica()) return false;
        for (BigComplex m : menoresPrincipales()) if (m.re.compareTo(tolerancia.negate()) < 0) return false;
        return true;
    }
    public final boolean esDefinidaNegativa() { return opuesta().esDefinidaPositiva(); }
    public final boolean esSemidefinidaNegativa() { return opuesta().esSemidefinidaPositiva(); }
    public final boolean esIndefinida() {
        if (!esHermitica()) return false;
        int[] i = inercia(); return i[0] > 0 && i[1] > 0;
    }
    public final boolean criterioSylvester() { return esDefinidaPositiva(); }
    /** Verifica definitud positiva directamente por el signo de todos los autovalores hermíticos. */
    public final boolean criterioAutovaloresDefinitud() {
        if (!esHermitica()) return false;
        ResultadoDiagonalizacion<M> eig = diagonalizacionJacobi(tolerancia, Math.max(200, 30 * filas() * filas()));
        for (BigComplex v : eig.autovalores()) {
            if (!cero(BigComplex.valueOf(v.im)) || v.re.compareTo(tolerancia) <= 0) return false;
        }
        return true;
    }
    public final M reducirFormaCuadratica() {
        if (!esHermitica()) throw new MatrizNoHermiticaException("La reducción de una forma cuadrática exige matriz hermítica");
        return diagonalizacionUnitaria().d();
    }
    public final M diagonalizarFormaCuadratica() { return reducirFormaCuadratica(); }
    public final M completarCuadrados() { return descomposicionLDLH().u(); }
    public final M matrizAsociadaFormaCuadratica() { return parteHermitica(); }

    public final M normalizarFilas() {
        BigComplex[][] d = copiaDatos();
        for (int i = 0; i < filas(); i++) {
            BigDecimal n = normaVector(d[i]);
            if (n.compareTo(tolerancia) <= 0) throw new DivisionPorCeroException("Fila nula");
            for (int j = 0; j < columnas(); j++) d[i][j] = d[i][j].divide(n, mathContext);
        }
        return crear(d, mathContext, tolerancia);
    }

    public final M normalizarColumnas() {
        return traspuesta().normalizarFilas().traspuesta();
    }

    public final BigComplex[] normalizarVector(BigComplex[] vector) {
        Objects.requireNonNull(vector, "El vector no puede ser null");
        if (vector.length == 0) throw new DimensionMatrizException("El vector no puede estar vacío");
        for (BigComplex z : vector) Objects.requireNonNull(z, "Un elemento del vector no puede ser null");
        BigDecimal n = normaVector(vector);
        if (n.compareTo(tolerancia) <= 0) throw new DivisionPorCeroException("Vector nulo");
        BigComplex[] salida = new BigComplex[vector.length];
        for (int i = 0; i < vector.length; i++) salida[i] = vector[i].divide(n, mathContext);
        return salida;
    }

    public final M gramSchmidt() { return descomposicionQRGramSchmidt().q(); }
    public final M gramSchmidtModificado() { return descomposicionQRGramSchmidtModificado().q(); }
    public final M matrizGram() { return adjuntaHermitica().producto(this); }
    public final boolean sonOrtogonales() {
        M g = matrizGram();
        for (int i = 0; i < g.filas(); i++) for (int j = 0; j < g.columnas(); j++) if (i != j && !g.cero(g.get(i, j))) return false;
        return true;
    }
    public final boolean sonOrtonormales() { return matrizGram().esIdentidad(); }
    public final M baseOrtonormalEspacioColumna() { return columnasLinealmenteIndependientes().gramSchmidtModificado(); }
    public final List<M> complementoOrtogonal() { return adjuntaHermitica().baseNucleo(); }

    public final M proyeccionDeVectorSobreVector(BigComplex[] vector, BigComplex[] direccion) {
        BigComplex den = productoInterior(direccion, direccion);
        if (cero(den)) throw new DivisionPorCeroException("Dirección nula");
        BigComplex factor = productoInterior(direccion, vector).divide(den, mathContext);
        BigComplex[][] d = new BigComplex[direccion.length][1];
        for (int i = 0; i < direccion.length; i++) d[i][0] = direccion[i].multiply(factor, mathContext);
        return crear(d, mathContext, tolerancia);
    }
    public final M proyeccionSobreEspacioColumna() { return matrizProyeccion(); }
    public final M matrizProyeccion() {
        M q = baseOrtonormalEspacioColumna();
        return q.producto(q.adjuntaHermitica());
    }
    public final M matrizProyeccionPorPseudoinversa() { return producto(pseudoinversaMoorePenrose()); }
    public final M proyectorComplementario() {
        return identidadInterna(filas()).resta(matrizProyeccionPorPseudoinversa());
    }

    public final ResultadoSVD<M> descomposicionSVD() {
        // SVD reducida mediante diagonalización unitaria de Jacobi sobre A*A y completado ortonormal de U.
        M gram = adjuntaHermitica().producto(this);
        ResultadoDiagonalizacion<M> eig = gram.diagonalizacionJacobi(tolerancia, Math.max(250, 30 * columnas() * columnas()));
        List<Integer> orden = new ArrayList<>(columnas());
        for (int i = 0; i < columnas(); i++) orden.add(i);
        orden.sort((i, j) -> eig.d().get(j, j).re.compareTo(eig.d().get(i, i).re));
        int k = Math.min(filas(), columnas());
        BigComplex[][] v = new BigComplex[columnas()][k];
        BigComplex[][] sigma = nuevosDatos(k, k, ZERO);
        for (int c = 0; c < k; c++) {
            int src = orden.get(c);
            for (int i = 0; i < columnas(); i++) v[i][c] = eig.p().get(i, src);
            BigDecimal ev = eig.d().get(src, src).re.max(BigDecimal.ZERO);
            sigma[c][c] = BigComplex.valueOf(ev.sqrt(mathContext));
        }
        M vm = crear(v, mathContext, tolerancia), sm = crear(sigma, mathContext, tolerancia);
        BigComplex[][] u = nuevosDatos(filas(), k, ZERO);
        M av = producto(vm);
        BigDecimal umbralSigma = tolerancia.multiply(BigDecimal.valueOf(10), mathContext);
        int columnasValidas = 0;
        for (int c = 0; c < k; c++) {
            BigDecimal sc = sm.get(c, c).re;
            if (sc.compareTo(umbralSigma) > 0) {
                BigComplex[] col = new BigComplex[filas()];
                for (int i = 0; i < filas(); i++) col[i] = av.get(i, c).divide(sc, mathContext);
                // Reortogonalizar frente a columnas previas de U
                for (int prev = 0; prev < columnasValidas; prev++) {
                    BigComplex dot = ZERO;
                    for (int i = 0; i < filas(); i++) dot = dot.add(u[i][prev].conjugate().multiply(col[i], mathContext), mathContext);
                    for (int i = 0; i < filas(); i++) col[i] = r(col[i].subtract(u[i][prev].multiply(dot, mathContext), mathContext));
                }
                BigDecimal nCol = normaVector(col);
                if (nCol.compareTo(tolerancia) > 0) {
                    for (int i = 0; i < filas(); i++) u[i][c] = r(col[i].divide(nCol, mathContext));
                    columnasValidas = c + 1;
                    continue;
                }
            }
            // Completado ortonormal de Gram-Schmidt para valores singulares nulos
            for (int cand = 0; cand < filas(); cand++) {
                BigComplex[] e = new BigComplex[filas()];
                Arrays.fill(e, ZERO);
                e[cand] = ONE;
                for (int prev = 0; prev < c; prev++) {
                    BigComplex dot = ZERO;
                    for (int i = 0; i < filas(); i++) dot = dot.add(u[i][prev].conjugate().multiply(e[i], mathContext), mathContext);
                    for (int i = 0; i < filas(); i++) e[i] = r(e[i].subtract(u[i][prev].multiply(dot, mathContext), mathContext));
                }
                BigDecimal nCand = normaVector(e);
                if (nCand.compareTo(new BigDecimal("1E-6")) > 0) {
                    for (int i = 0; i < filas(); i++) u[i][c] = r(e[i].divide(nCand, mathContext));
                    break;
                }
            }
        }
        M um = crear(u, mathContext, tolerancia);
        BigDecimal error = distanciaFrobenius(um.producto(sm).producto(vm.adjuntaHermitica()));
        return new ResultadoSVD<>(um, sm, vm, error);
    }

    public final ResultadoSVD<M> svdReducida() { return descomposicionSVD(); }
    public final ResultadoSVD<M> svdTruncada(int rango) {
        if (rango <= 0 || rango > Math.min(filas(), columnas())) throw new DimensionMatrizException("Rango truncado inválido");
        ResultadoSVD<M> s = descomposicionSVD();
        M u = s.u().submatriz(0, filas(), 0, rango);
        M sigma = s.sigma().submatriz(0, rango, 0, rango);
        M v = s.v().submatriz(0, columnas(), 0, rango);
        return new ResultadoSVD<>(u, sigma, v, distanciaFrobenius(u.producto(sigma).producto(v.adjuntaHermitica())));
    }
    public final M aproximacionRangoBajo(int rango) {
        ResultadoSVD<M> s = svdTruncada(rango);
        return s.u().producto(s.sigma()).producto(s.v().adjuntaHermitica());
    }
    public final M comprimirPorSVD(int rango) { return aproximacionRangoBajo(rango); }
    public final M reconstruirDesdeSVD(ResultadoSVD<M> s) {
        Objects.requireNonNull(s, "El resultado SVD no puede ser null");
        return s.u().producto(s.sigma()).producto(s.v().adjuntaHermitica());
    }

    public final ResultadoQR<M> descomposicionPolar() {
        M p = adjuntaHermitica().producto(this).raizCuadradaPrincipal();
        M u = producto(p.pseudoinversaMoorePenrose());
        return new ResultadoQR<>(u, p, distanciaFrobenius(u.producto(p)),
                u.adjuntaHermitica().producto(u).distanciaFrobenius(identidadInterna(u.columnas())));
    }

    public final ResultadoQR<M> descomposicionSchur() {
        exigirCuadrada();
        M t = comoEste(this), qTotal = identidadInterna(filas());
        for (int i = 0; i < 500; i++) {
            ResultadoQR<M> qr = t.descomposicionQRHouseholder();
            t = qr.r().producto(qr.q());
            qTotal = qTotal.producto(qr.q());
            if (t.resta(t.triangularSuperior()).normaFrobenius().compareTo(tolerancia.multiply(BigDecimal.valueOf(100))) <= 0) break;
        }
        return new ResultadoQR<>(qTotal, t, distanciaFrobenius(qTotal.producto(t).producto(qTotal.adjuntaHermitica())),
                qTotal.adjuntaHermitica().producto(qTotal).distanciaFrobenius(identidadInterna(filas())));
    }
    public final ResultadoQR<M> descomposicionSchurCompleja() { return descomposicionSchur(); }

    /** Reducción unitaria de semejanza a forma de Hessenberg superior mediante reflexiones de Householder. */
    public final M reduccionHessenberg() {
        exigirCuadrada();
        int n = filas();
        BigComplex[][] h = copiaDatos();
        for (int k = 0; k < n - 2; k++) {
            int len = n - k - 1;
            BigComplex[] x = new BigComplex[len];
            for (int i = 0; i < len; i++) x[i] = h[k + 1 + i][k];
            BigDecimal normaX = normaVector(x);
            if (normaX.compareTo(tolerancia) <= 0) continue;
            BigComplex fase = cero(x[0]) ? ONE : x[0].divide(x[0].abs(mathContext), mathContext);
            BigComplex[] v = x.clone();
            v[0] = r(v[0].add(fase.multiply(normaX, mathContext), mathContext));
            BigDecimal normaV = normaVector(v);
            if (normaV.compareTo(tolerancia) <= 0) continue;
            for (int i = 0; i < len; i++) v[i] = r(v[i].divide(normaV, mathContext));
            // H_k * H (filas k+1..n-1, columnas k..n-1)
            for (int j = k; j < n; j++) {
                BigComplex dot = ZERO;
                for (int i = 0; i < len; i++) dot = dot.add(v[i].conjugate().multiply(h[k + 1 + i][j], mathContext), mathContext);
                BigComplex dosDot = r(dot.multiply(BigDecimal.TWO, mathContext));
                for (int i = 0; i < len; i++)
                    h[k + 1 + i][j] = r(h[k + 1 + i][j].subtract(v[i].multiply(dosDot, mathContext), mathContext));
            }
            for (int i = k + 2; i < n; i++) h[i][k] = ZERO;
            // H * H_k (filas 0..n-1, columnas k+1..n-1)
            for (int i = 0; i < n; i++) {
                BigComplex dot = ZERO;
                for (int j = 0; j < len; j++) dot = dot.add(h[i][k + 1 + j].multiply(v[j], mathContext), mathContext);
                BigComplex dosDot = r(dot.multiply(BigDecimal.TWO, mathContext));
                for (int j = 0; j < len; j++)
                    h[i][k + 1 + j] = r(h[i][k + 1 + j].subtract(dosDot.multiply(v[j].conjugate(), mathContext), mathContext));
            }
        }
        return crear(h, mathContext, tolerancia);
    }

    /** Bidiagonalización de Golub-Kahan mediante reflexiones de Householder bilaterales (U* A V = B). */
    public final M bidiagonalizacion() {
        int m = filas(), n = columnas(), kmax = Math.min(m, n);
        BigComplex[][] b = copiaDatos();
        for (int k = 0; k < kmax; k++) {
            // Reflector izquierdo para anular b[k+1..m-1][k]
            int lenL = m - k;
            if (lenL > 1) {
                BigComplex[] x = new BigComplex[lenL];
                for (int i = 0; i < lenL; i++) x[i] = b[k + i][k];
                BigDecimal normaX = normaVector(x);
                if (normaX.compareTo(tolerancia) > 0) {
                    BigComplex fase = cero(x[0]) ? ONE : x[0].divide(x[0].abs(mathContext), mathContext);
                    BigComplex[] v = x.clone();
                    v[0] = r(v[0].add(fase.multiply(normaX, mathContext), mathContext));
                    BigDecimal normaV = normaVector(v);
                    if (normaV.compareTo(tolerancia) > 0) {
                        for (int i = 0; i < lenL; i++) v[i] = r(v[i].divide(normaV, mathContext));
                        for (int j = k; j < n; j++) {
                            BigComplex dot = ZERO;
                            for (int i = 0; i < lenL; i++) dot = dot.add(v[i].conjugate().multiply(b[k + i][j], mathContext), mathContext);
                            BigComplex dosDot = r(dot.multiply(BigDecimal.TWO, mathContext));
                            for (int i = 0; i < lenL; i++)
                                b[k + i][j] = r(b[k + i][j].subtract(v[i].multiply(dosDot, mathContext), mathContext));
                        }
                        for (int i = k + 1; i < m; i++) b[i][k] = ZERO;
                    }
                }
            }
            // Reflector derecho para anular b[k][k+2..n-1]
            int lenR = n - k - 1;
            if (lenR > 1) {
                BigComplex[] y = new BigComplex[lenR];
                for (int j = 0; j < lenR; j++) y[j] = b[k][k + 1 + j].conjugate();
                BigDecimal normaY = normaVector(y);
                if (normaY.compareTo(tolerancia) > 0) {
                    BigComplex fase = cero(y[0]) ? ONE : y[0].divide(y[0].abs(mathContext), mathContext);
                    BigComplex[] v = y.clone();
                    v[0] = r(v[0].add(fase.multiply(normaY, mathContext), mathContext));
                    BigDecimal normaV = normaVector(v);
                    if (normaV.compareTo(tolerancia) > 0) {
                        for (int j = 0; j < lenR; j++) v[j] = r(v[j].divide(normaV, mathContext));
                        for (int i = k; i < m; i++) {
                            BigComplex dot = ZERO;
                            for (int j = 0; j < lenR; j++) dot = dot.add(b[i][k + 1 + j].multiply(v[j], mathContext), mathContext);
                            BigComplex dosDot = r(dot.multiply(BigDecimal.TWO, mathContext));
                            for (int j = 0; j < lenR; j++)
                                b[i][k + 1 + j] = r(b[i][k + 1 + j].subtract(dosDot.multiply(v[j].conjugate(), mathContext), mathContext));
                        }
                        for (int j = k + 2; j < n; j++) b[k][j] = ZERO;
                    }
                }
            }
        }
        return crear(b, mathContext, tolerancia);
    }
    public final ResultadoQR<M> factorizacionDeRango() {
        M c = columnasLinealmenteIndependientes();
        M f = c.pseudoinversaMoorePenrose().producto(this);
        return new ResultadoQR<>(c, f, distanciaFrobenius(c.producto(f)), BigDecimal.ZERO);
    }
    public final ResultadoQR<M> factorizacionCUR(int rango) {
        if (rango <= 0 || rango > Math.min(filas(), columnas())) throw new DimensionMatrizException("Rango CUR inválido");
        int[] idx = new int[rango];
        for (int i = 0; i < rango; i++) idx[i] = i;
        M c = extraerColumnas(idx), r = extraerFilas(idx);
        M u = c.pseudoinversaMoorePenrose().producto(this).producto(r.pseudoinversaMoorePenrose());
        return new ResultadoQR<>(c, u.producto(r), distanciaFrobenius(c.producto(u).producto(r)), BigDecimal.ZERO);
    }
    public final ResultadoQR<M> factorizacionNoNegativa(int rango, int iteraciones) {
        if (!todosReales() || !esNoNegativa()) throw new OperacionNoDefinidaException("NMF exige matriz real no negativa");
        if (rango <= 0 || rango > Math.min(filas(), columnas()) || iteraciones <= 0) throw new DimensionMatrizException("Parámetros NMF inválidos");
        Random random = new Random(31);
        BigComplex[][] w0 = new BigComplex[filas()][rango], h0 = new BigComplex[rango][columnas()];
        for (int i = 0; i < filas(); i++) for (int k = 0; k < rango; k++) w0[i][k] = Complejos.de(0.1 + random.nextDouble());
        for (int k = 0; k < rango; k++) for (int j = 0; j < columnas(); j++) h0[k][j] = Complejos.de(0.1 + random.nextDouble());
        M w = crear(w0, mathContext, tolerancia), h = crear(h0, mathContext, tolerancia);
        BigDecimal eps = new BigDecimal("1E-30");
        for (int it = 0; it < iteraciones; it++) {
            M numH = w.adjuntaHermitica().producto(this);
            M denH = w.adjuntaHermitica().producto(w).producto(h).map(z -> z.add(eps, mathContext));
            h = h.productoHadamard(numH.cocienteHadamard(denH)).parteReal();
            M numW = producto(h.adjuntaHermitica());
            M denW = w.producto(h).producto(h.adjuntaHermitica()).map(z -> z.add(eps, mathContext));
            w = w.productoHadamard(numW.cocienteHadamard(denW)).parteReal();
        }
        return new ResultadoQR<>(w, h, distanciaFrobenius(w.producto(h)), BigDecimal.ZERO);
    }
    public final ResultadoDiagonalizacion<M> descomposicionPorValoresPropios() { return diagonalizacion(); }

    public final M exponencial() { return exponencialPorPade(); }
    public final M exponencialPorSerie() { return exponencialPorSerie(tolerancia, 500); }
    public final M exponencialPorSerie(BigDecimal tol, int maxTerminos) {
        exigirCuadrada();
        Complejos.validarTolerancia(tol);
        if (maxTerminos <= 0) throw new IllegalArgumentException("Máximo de términos no positivo");
        M suma = identidadInterna(filas()), termino = identidadInterna(filas());
        for (int k = 1; k <= maxTerminos; k++) {
            termino = termino.producto(this).dividirPorEscalar(BigDecimal.valueOf(k));
            suma = suma.suma(termino);
            if (termino.normaFrobenius().compareTo(tol) <= 0) return suma;
        }
        throw new comun.excepciones.ConvergenciaException("La serie exponencial no alcanzó la tolerancia");
    }

    /**
     * Exponencial matricial mediante escalado y cuadratura con aproximante diagonal
     * de Padé [13/13] (algoritmo de Higham).
     */
    public final M exponencialPorPade() {
        exigirCuadrada();
        BigDecimal norma = normaUno();
        int s = 0;
        BigDecimal umbral = new BigDecimal("0.1");
        BigDecimal escala = BigDecimal.ONE;
        while (norma.divide(escala, mathContext).compareTo(umbral) > 0) {
            escala = escala.multiply(BigDecimal.TWO, mathContext);
            s++;
        }
        M a = s == 0 ? comoEste(this) : dividirPorEscalar(escala);
        int p = 13;
        BigDecimal[] b = new BigDecimal[p + 1];
        b[0] = BigDecimal.ONE;
        for (int k = 1; k <= p; k++) {
            b[k] = b[k - 1].multiply(BigDecimal.valueOf(p - k + 1L), mathContext)
                    .divide(BigDecimal.valueOf((long) (2 * p - k + 1) * k), mathContext);
        }
        M id = identidadInterna(filas());
        M a2 = a.producto(a);
        M par = id.productoEscalar(b[0]);
        M impar = id.productoEscalar(b[1]);
        M potPar = id;
        for (int k = 2; k <= p; k += 2) {
            potPar = potPar.producto(a2);
            par = par.suma(potPar.productoEscalar(b[k]));
            if (k + 1 <= p) impar = impar.suma(potPar.productoEscalar(b[k + 1]));
        }
        M u = a.producto(impar);
        M numerador = par.suma(u);
        M denominador = par.resta(u);
        M e = denominador.resolverPorLU(numerador);
        for (int i = 0; i < s; i++) e = e.producto(e);
        return e;
    }
    public final M exponencialPorDiagonalizacion() {
        ResultadoDiagonalizacion<M> d = diagonalizacion();
        M fd = d.d().mapPosicional((i, j, z) -> i == j ? BigComplexMath.exp(z, mathContext) : ZERO);
        return d.p().producto(fd).producto(d.inversaP());
    }

    /** Derivada de Fréchet L_exp(A, E) mediante la matriz triangular por bloques [A E; 0 A]. */
    public final M derivadaFrechetExponencial(MatrizCompleja direccion) {
        exigirCuadrada();
        mismasDimensiones(direccion);
        M cero = crear(nuevosDatos(filas(), filas(), ZERO), mathContext, tolerancia);
        M bloque = ensamblarBloques(new MatrizCompleja[][]{{this, direccion}, {cero, this}});
        return bloque.exponencialPorPade().submatriz(0, filas(), filas(), 2 * filas());
    }

    /**
     * Logaritmo principal mediante escalado inverso por raíces cuadradas sucesivas
     * y serie de Mercator: log(A) = 2^s · log(A^{1/2^s}). Rechaza matrices con
     * autovalores en el corte de rama (-∞, 0].
     */
    public final M logaritmoPrincipal() {
        exigirCuadrada();
        if (esSingular()) throw new OperacionNoDefinidaException("El logaritmo principal no está definido para matrices singulares");
        for (BigComplex ev : autovalores()) {
            if (cero(BigComplex.valueOf(ev.im)) && ev.re.compareTo(tolerancia) <= 0) {
                throw new OperacionNoDefinidaException("El logaritmo principal no admite autovalores en (-∞, 0]");
            }
        }
        M actual = comoEste(this);
        M id = identidadInterna(filas());
        int s = 0;
        BigDecimal mitad = new BigDecimal("0.5");
        while (actual.resta(id).normaUno().compareTo(mitad) >= 0 && s < 30) {
            actual = actual.raizCuadradaPrincipal();
            s++;
        }
        M x = actual.resta(id);
        if (x.normaUno().compareTo(BigDecimal.ONE) >= 0) {
            return funcionPorSchur(z -> BigComplexMath.log(z, mathContext));
        }
        M suma = comoEste(x), potencia = comoEste(x);
        for (int k = 2; k <= 500; k++) {
            potencia = potencia.producto(x);
            M termino = potencia.dividirPorEscalar(BigDecimal.valueOf(k));
            suma = (k & 1) == 0 ? suma.resta(termino) : suma.suma(termino);
            if (termino.normaFrobenius().compareTo(tolerancia) <= 0) {
                return s == 0 ? suma : suma.productoEscalar(BigDecimal.TWO.pow(s));
            }
        }
        throw new comun.excepciones.ConvergenciaException("El logaritmo no convergió");
    }

    public final M raizCuadradaPrincipal() { return raizKesimaPrincipal(BigInteger.TWO); }
    public final M raizKesimaPrincipal(int k) { return raizKesimaPrincipal(BigInteger.valueOf(k)); }
    public final M raizKesimaPrincipal(BigInteger k) {
        exigirCuadrada();
        Objects.requireNonNull(k, "El índice de raíz no puede ser null");
        if (k.signum() <= 0) throw new IllegalArgumentException("Índice de raíz no positivo");
        if (k.equals(BigInteger.ONE)) return comoEste(this);
        BigDecimal kk = new BigDecimal(k);
        if (esDiagonal()) return mapPosicional((i, j, z) -> i == j
                ? BigComplexMath.root(z, BigComplex.valueOf(kk), mathContext) : ZERO);
        if (esSingular()) throw new OperacionNoDefinidaException("La raíz principal iterativa requiere matriz invertible");
        M x = identidadInterna(filas());
        BigInteger kMenos1Int = k.subtract(BigInteger.ONE);
        BigDecimal km1 = new BigDecimal(kMenos1Int);
        for (int it = 0; it < 200; it++) {
            M siguiente = x.productoEscalar(km1).suma(producto(x.potencia(kMenos1Int).inversa())).dividirPorEscalar(kk);
            if (siguiente.distanciaFrobenius(x).compareTo(tolerancia) <= 0) return siguiente;
            x = siguiente;
        }
        throw new comun.excepciones.ConvergenciaException("La raíz principal no convergió");
    }

    public final M seno() { return serieTrigonometrica(true, false); }
    public final M coseno() { return serieTrigonometrica(false, false); }
    public final M senoHiperbolico() { return serieTrigonometrica(true, true); }
    public final M cosenoHiperbolico() { return serieTrigonometrica(false, true); }
    private M serieTrigonometrica(boolean impar, boolean hiperbolica) {
        exigirCuadrada();
        M suma = impar ? comoEste(this) : identidadInterna(filas());
        M termino = comoEste(suma);
        int inicio = impar ? 1 : 0;
        M a2 = producto(this);
        for (int n = 1; n < 200; n++) {
            long d1 = inicio + 2L * n - 1, d2 = inicio + 2L * n;
            termino = termino.producto(a2).dividirPorEscalar(BigDecimal.valueOf(d1 * d2));
            if (!hiperbolica) termino = termino.opuesta();
            suma = suma.suma(termino);
            if (termino.normaFrobenius().compareTo(tolerancia) <= 0) return suma;
        }
        throw new comun.excepciones.ConvergenciaException("Serie matricial no convergente");
    }
    public final M tangente() { return seno().dividirPorDerecha(coseno()); }

    /** Función signo matricial mediante iteración de Newton-Roberts: X_{k+1} = (X_k + X_k⁻¹) / 2. */
    public final M signoMatricial() {
        exigirCuadrada();
        if (esSingular()) throw new OperacionNoDefinidaException("El signo matricial no está definido con autovalores nulos");
        for (BigComplex ev : autovalores()) {
            if (ev.re.abs().compareTo(tolerancia) <= 0) {
                throw new OperacionNoDefinidaException("El signo matricial no está definido con autovalores imaginarios puros");
            }
        }
        M x = comoEste(this);
        for (int it = 0; it < 200; it++) {
            M siguiente = x.suma(x.inversa()).dividirPorEscalar(BigDecimal.TWO);
            if (siguiente.distanciaFrobenius(x).compareTo(tolerancia) <= 0) return siguiente;
            x = siguiente;
        }
        throw new comun.excepciones.ConvergenciaException("La iteración de Newton-Roberts para el signo matricial no convergió");
    }

    public final M valorAbsolutoMatricial() { return adjuntaHermitica().producto(this).raizCuadradaPrincipal(); }
    public final M funcionRacional(BigComplex[] numerador, BigComplex[] denominador) {
        return evaluarPolinomio(numerador).dividirPorDerecha(evaluarPolinomio(denominador));
    }
    public final M funcionAnalitica(UnaryOperator<BigComplex> funcion) {
        Objects.requireNonNull(funcion, "La función no puede ser null");
        return funcionPorSchur(funcion);
    }
    public final M funcionPorJordan(UnaryOperator<BigComplex> funcion) {
        Objects.requireNonNull(funcion, "La función no puede ser null");
        ResultadoDiagonalizacion<M> d = diagonalizacion();
        M fd = d.d().mapPosicional((i, j, z) -> i == j ? Objects.requireNonNull(funcion.apply(z)) : ZERO);
        return d.p().producto(fd).producto(d.inversaP());
    }
    public final M funcionPorSchur(UnaryOperator<BigComplex> funcion) {
        Objects.requireNonNull(funcion, "La función no puede ser null");
        if (esNormal()) return funcionPorJordan(funcion);
        throw new OperacionNoDefinidaException("La evaluación escalar de Schur requiere matriz normal");
    }

    public final ResultadoIterativo<M> resolverJacobi(MatrizCompleja b, BigDecimal tol, int maxIteraciones) {
        exigirSistemaIterativo(b, tol, maxIteraciones);
        M bm = comoEste(b), x = crear(nuevosDatos(columnas(), b.columnas(), ZERO), mathContext, tolerancia);
        BigDecimal residuo = residuoAXmenosB(x, bm);
        for (int it = 1; it <= maxIteraciones; it++) {
            BigComplex[][] siguiente = nuevosDatos(columnas(), b.columnas(), ZERO);
            for (int i = 0; i < filas(); i++) {
                if (cero(get(i, i))) throw new DivisionPorCeroException("Jacobi requiere diagonal no nula");
                for (int c = 0; c < b.columnas(); c++) {
                    BigComplex s = bm.get(i, c);
                    for (int j = 0; j < columnas(); j++) if (j != i)
                        s = s.subtract(get(i, j).multiply(x.get(j, c), mathContext), mathContext);
                    siguiente[i][c] = s.divide(get(i, i), mathContext);
                }
            }
            x = crear(siguiente, mathContext, tolerancia);
            residuo = residuoAXmenosB(x, bm);
            if (residuo.compareTo(tol) <= 0) return new ResultadoIterativo<>(x, it, residuo, true);
        }
        return new ResultadoIterativo<>(x, maxIteraciones, residuo, false);
    }

    public final ResultadoIterativo<M> resolverGaussSeidel(MatrizCompleja b, BigDecimal tol, int maxIteraciones) {
        return resolverSOR(b, BigDecimal.ONE, tol, maxIteraciones);
    }

    public final ResultadoIterativo<M> resolverSOR(MatrizCompleja b, BigDecimal omega,
                                                   BigDecimal tol, int maxIteraciones) {
        exigirSistemaIterativo(b, tol, maxIteraciones);
        if (omega == null || omega.signum() <= 0 || omega.compareTo(BigDecimal.TWO) >= 0)
            throw new IllegalArgumentException("SOR exige 0 < omega < 2");
        M bm = comoEste(b);
        BigComplex[][] xd = nuevosDatos(columnas(), b.columnas(), ZERO);
        BigDecimal residuo = new BigDecimal("1E100");
        for (int it = 1; it <= maxIteraciones; it++) {
            for (int i = 0; i < filas(); i++) {
                if (cero(get(i, i))) throw new DivisionPorCeroException("SOR requiere diagonal no nula");
                for (int c = 0; c < b.columnas(); c++) {
                    BigComplex s = bm.get(i, c);
                    for (int j = 0; j < columnas(); j++) if (j != i)
                        s = s.subtract(get(i, j).multiply(xd[j][c], mathContext), mathContext);
                    BigComplex gs = s.divide(get(i, i), mathContext);
                    xd[i][c] = xd[i][c].multiply(BigDecimal.ONE.subtract(omega), mathContext)
                            .add(gs.multiply(omega, mathContext), mathContext);
                }
            }
            M x = crear(xd, mathContext, tolerancia);
            residuo = residuoAXmenosB(x, bm);
            if (residuo.compareTo(tol) <= 0) return new ResultadoIterativo<>(x, it, residuo, true);
        }
        return new ResultadoIterativo<>(crear(xd, mathContext, tolerancia), maxIteraciones, residuo, false);
    }

    public final ResultadoIterativo<M> gradienteConjugado(MatrizCompleja b, BigDecimal tol, int maxIteraciones) {
        exigirSistemaIterativo(b, tol, maxIteraciones);
        if (!esHermiticaDefinidaPositiva()) throw new NoDefinidaPositivaException("CG exige matriz hermítica definida positiva");
        if (b.columnas() != 1) throw new DimensionMatrizException("CG implementa un vector derecho");
        M bm = comoEste(b), x = crear(nuevosDatos(columnas(), 1, ZERO), mathContext, tolerancia);
        M rvec = bm.resta(producto(x)), p = comoEste(rvec);
        BigComplex rsold = rvec.productoFrobenius(rvec);
        BigDecimal residuo = rsold.abs(mathContext).sqrt(mathContext);
        if (residuo.compareTo(tol) <= 0) return new ResultadoIterativo<>(x, 0, residuo, true);
        for (int it = 1; it <= maxIteraciones; it++) {
            M ap = producto(p);
            BigComplex pAp = p.productoFrobenius(ap);
            if (cero(pAp)) break;
            BigComplex alpha = rsold.divide(pAp, mathContext);
            x = x.suma(p.productoEscalar(alpha));
            rvec = rvec.resta(ap.productoEscalar(alpha));
            BigComplex rsnew = rvec.productoFrobenius(rvec);
            residuo = rsnew.abs(mathContext).sqrt(mathContext);
            if (residuo.compareTo(tol) <= 0) return new ResultadoIterativo<>(x, it, residuo, true);
            p = rvec.suma(p.productoEscalar(rsnew.divide(rsold, mathContext)));
            rsold = rsnew;
        }
        return new ResultadoIterativo<>(x, maxIteraciones, residuo, false);
    }

    /**
     * GMRES completo sin reinicio, con base de Arnoldi y mínimos cuadrados en
     * cada iteración.
     */
    public final ResultadoIterativo<M> GMRES(MatrizCompleja b, BigDecimal tol, int maxIteraciones) {
        exigirSistemaIterativo(b, tol, maxIteraciones);
        if (b.columnas() != 1) throw new DimensionMatrizException("GMRES implementa un vector derecho");
        M bm = comoEste(b), x0 = crear(nuevosDatos(columnas(), 1, ZERO), mathContext, tolerancia);
        M r0 = bm.resta(producto(x0));
        BigDecimal beta = r0.normaFrobenius();
        if (beta.compareTo(tol) <= 0) return new ResultadoIterativo<>(x0, 0, beta, true);
        List<M> q = new ArrayList<>();
        q.add(r0.dividirPorEscalar(beta));
        BigComplex[][] h = nuevosDatos(maxIteraciones + 1, maxIteraciones, ZERO);
        M mejor = x0;
        BigDecimal residuo = beta;
        for (int k = 0; k < maxIteraciones; k++) {
            M v = producto(q.get(k));
            for (int j = 0; j <= k; j++) {
                h[j][k] = q.get(j).productoFrobenius(v);
                v = v.resta(q.get(j).productoEscalar(h[j][k]));
            }
            h[k + 1][k] = BigComplex.valueOf(v.normaFrobenius());
            if (!cero(h[k + 1][k])) q.add(v.dividirPorEscalar(h[k + 1][k]));
            BigComplex[][] hk = new BigComplex[k + 2][k + 1];
            for (int i = 0; i < k + 2; i++) System.arraycopy(h[i], 0, hk[i], 0, k + 1);
            M hm = crear(hk, mathContext, tolerancia);
            BigComplex[][] e = nuevosDatos(k + 2, 1, ZERO); e[0][0] = BigComplex.valueOf(beta);
            M y = hm.minimosCuadrados(crear(e, mathContext, tolerancia));
            M qmat = ensamblarColumnas(q.subList(0, k + 1));
            mejor = x0.suma(qmat.producto(y));
            residuo = residuoAXmenosB(mejor, bm);
            if (residuo.compareTo(tol) <= 0) return new ResultadoIterativo<>(mejor, k + 1, residuo, true);
            if (q.size() == k + 1) break;
        }
        return new ResultadoIterativo<>(mejor, Math.min(maxIteraciones, q.size()), residuo, false);
    }

    /** Gradiente biconjugado clásico (BiCG) empleando A y A* para sistemas no hermíticos. */
    public final ResultadoIterativo<M> BiCG(MatrizCompleja b, BigDecimal tol, int maxIteraciones) {
        exigirSistemaIterativo(b, tol, maxIteraciones);
        if (b.columnas() != 1) throw new DimensionMatrizException("BiCG implementa un vector derecho");
        M bm = comoEste(b), ah = adjuntaHermitica();
        M x = crear(nuevosDatos(columnas(), 1, ZERO), mathContext, tolerancia);
        M rv = bm.resta(producto(x));
        BigDecimal residuo = rv.normaFrobenius();
        if (residuo.compareTo(tol) <= 0) return new ResultadoIterativo<>(x, 0, residuo, true);
        M rTilde = comoEste(rv), p = comoEste(rv), pTilde = comoEste(rv);
        BigComplex rho = rTilde.productoFrobenius(rv);
        for (int it = 1; it <= maxIteraciones; it++) {
            if (cero(rho)) break;
            M q = producto(p);
            M qTilde = ah.producto(pTilde);
            BigComplex denom = pTilde.productoFrobenius(q);
            if (cero(denom)) break;
            BigComplex alpha = rho.divide(denom, mathContext);
            x = x.suma(p.productoEscalar(alpha));
            rv = rv.resta(q.productoEscalar(alpha));
            rTilde = rTilde.resta(qTilde.productoEscalar(alpha.conjugate()));
            residuo = rv.normaFrobenius();
            if (residuo.compareTo(tol) <= 0) return new ResultadoIterativo<>(x, it, residuo, true);
            BigComplex rhoNuevo = rTilde.productoFrobenius(rv);
            BigComplex beta = rhoNuevo.divide(rho, mathContext);
            p = rv.suma(p.productoEscalar(beta));
            pTilde = rTilde.suma(pTilde.productoEscalar(beta.conjugate()));
            rho = rhoNuevo;
        }
        return new ResultadoIterativo<>(x, maxIteraciones, residuo, false);
    }

    public final ResultadoIterativo<M> BiCGSTAB(MatrizCompleja b, BigDecimal tol, int maxIteraciones) {
        exigirSistemaIterativo(b, tol, maxIteraciones);
        if (b.columnas() != 1) throw new DimensionMatrizException("BiCGSTAB implementa un vector derecho");
        M bm = comoEste(b), x = crear(nuevosDatos(columnas(), 1, ZERO), mathContext, tolerancia);
        M rv = bm.resta(producto(x)), r0 = comoEste(rv);
        M p = comoEste(rv), v = crear(nuevosDatos(filas(), 1, ZERO), mathContext, tolerancia);
        BigComplex rhoOld = ONE, alpha = ONE, omega = ONE;
        BigDecimal residuo = rv.normaFrobenius();
        if (residuo.compareTo(tol) <= 0) return new ResultadoIterativo<>(x, 0, residuo, true);
        for (int it = 1; it <= maxIteraciones; it++) {
            BigComplex rho = r0.productoFrobenius(rv);
            if (cero(rho)) break;
            if (it > 1) {
                BigComplex beta = rho.divide(rhoOld, mathContext).multiply(alpha.divide(omega, mathContext), mathContext);
                p = rv.suma(p.resta(v.productoEscalar(omega)).productoEscalar(beta));
            }
            v = producto(p);
            BigComplex r0v = r0.productoFrobenius(v);
            if (cero(r0v)) break;
            alpha = rho.divide(r0v, mathContext);
            M s = rv.resta(v.productoEscalar(alpha));
            if (s.normaFrobenius().compareTo(tol) <= 0) {
                x = x.suma(p.productoEscalar(alpha));
                return new ResultadoIterativo<>(x, it, s.normaFrobenius(), true);
            }
            M t = producto(s);
            BigComplex tt = t.productoFrobenius(t);
            if (cero(tt)) break;
            omega = t.productoFrobenius(s).divide(tt, mathContext);
            x = x.suma(p.productoEscalar(alpha)).suma(s.productoEscalar(omega));
            rv = s.resta(t.productoEscalar(omega));
            residuo = rv.normaFrobenius();
            if (residuo.compareTo(tol) <= 0) return new ResultadoIterativo<>(x, it, residuo, true);
            if (cero(omega)) break;
            rhoOld = rho;
        }
        return new ResultadoIterativo<>(x, maxIteraciones, residuo, false);
    }

    public final ResultadoAutovalor<M> metodoPotenciaInversa(BigDecimal tol, int maxIteraciones) {
        exigirCuadrada();
        Complejos.validarTolerancia(tol);
        if (maxIteraciones <= 0) throw new IllegalArgumentException("Máximo de iteraciones no positivo");
        return inversa().metodoDeLaPotencia(tol, maxIteraciones);
    }
    public final ResultadoAutovalor<M> potenciaInversa(BigDecimal tol, int maxIteraciones) {
        ResultadoAutovalor<M> r = metodoPotenciaInversa(tol, maxIteraciones);
        return new ResultadoAutovalor<>(r.autovalor().reciprocal(mathContext), r.autovector(),
                r.iteraciones(), r.residuo(), r.convergio());
    }
    public final ResultadoAutovalor<M> iteracionCocienteRayleigh(BigDecimal tol, int maxIteraciones) {
        exigirCuadrada();
        Complejos.validarTolerancia(tol);
        if (maxIteraciones <= 0) throw new IllegalArgumentException("Máximo de iteraciones no positivo");
        M v = crear(nuevosDatos(filas(), 1, ONE), mathContext, tolerancia).normalizarColumnas();
        BigComplex mu = v.adjuntaHermitica().producto(producto(v)).get(0, 0);
        BigDecimal residuo = producto(v).resta(v.productoEscalar(mu)).normaFrobenius();
        if (residuo.compareTo(tol) <= 0) return new ResultadoAutovalor<>(mu, v, 0, residuo, true);
        for (int it = 1; it <= maxIteraciones; it++) {
            M desplazada = resta(identidadInterna(filas()).productoEscalar(mu));
            M y;
            try { y = desplazada.resolver(v); }
            catch (MatrizSingularException | OperacionNoDefinidaException e) {
                return new ResultadoAutovalor<>(mu, v, it, BigDecimal.ZERO, true);
            }
            v = y.normalizarColumnas();
            mu = v.adjuntaHermitica().producto(producto(v)).get(0, 0);
            residuo = producto(v).resta(v.productoEscalar(mu)).normaFrobenius();
            if (residuo.compareTo(tol) <= 0) return new ResultadoAutovalor<>(mu, v, it, residuo, true);
        }
        return new ResultadoAutovalor<>(mu, v, maxIteraciones, residuo, false);
    }
    public final ResultadoQR<M> algoritmoQR(BigDecimal tol, int maxIteraciones) {
        M t = algoritmoQRParaAutovalores(tol, maxIteraciones);
        return new ResultadoQR<>(identidadInterna(filas()), t, t.resta(t.triangularSuperior()).normaFrobenius(), BigDecimal.ZERO);
    }

    /** Iteración de Lanczos hermítica de 3 términos (con reortogonalización completa). */
    public final ResultadoQR<M> Lanczos(int pasos) {
        if (!esHermitica()) throw new MatrizNoHermiticaException("Lanczos exige hermiticidad");
        if (pasos <= 0 || pasos > filas()) throw new DimensionMatrizException("Pasos de Lanczos inválidos");
        List<M> q = new ArrayList<>(pasos);
        q.add(crear(nuevosDatos(filas(), 1, ONE), mathContext, tolerancia).normalizarColumnas());
        BigComplex[][] t = nuevosDatos(pasos, pasos, ZERO);
        BigDecimal betaPrev = BigDecimal.ZERO;
        for (int k = 0; k < pasos; k++) {
            M w = producto(q.get(k));
            if (k > 0) w = w.resta(q.get(k - 1).productoEscalar(betaPrev));
            BigComplex alpha = BigComplex.valueOf(q.get(k).productoFrobenius(w).re);
            t[k][k] = alpha;
            w = w.resta(q.get(k).productoEscalar(alpha));
            // Reortogonalización completa contra la base de Krylov para estabilidad numérica
            for (int j = 0; j <= k; j++) {
                BigComplex proj = q.get(j).productoFrobenius(w);
                w = w.resta(q.get(j).productoEscalar(proj));
            }
            if (k + 1 < pasos) {
                BigDecimal beta = w.normaFrobenius();
                if (beta.compareTo(tolerancia) <= 0) break;
                t[k + 1][k] = BigComplex.valueOf(beta);
                t[k][k + 1] = BigComplex.valueOf(beta);
                q.add(w.dividirPorEscalar(beta));
                betaPrev = beta;
            }
        }
        int m = q.size();
        M qm = ensamblarColumnas(q);
        M tm = crear(subArreglo(t, 0, m, 0, m), mathContext, tolerancia);
        return new ResultadoQR<>(qm, tm, producto(qm).resta(qm.producto(tm)).normaFrobenius(),
                qm.adjuntaHermitica().producto(qm).distanciaFrobenius(identidadInterna(m)));
    }

    public final ResultadoQR<M> Arnoldi(int pasos) {
        exigirCuadrada();
        if (pasos <= 0 || pasos > filas()) throw new DimensionMatrizException("Pasos de Krylov inválidos");
        BigComplex[][] inicial = nuevosDatos(filas(), 1, ONE);
        List<M> q = new ArrayList<>();
        q.add(crear(inicial, mathContext, tolerancia).normalizarColumnas());
        BigComplex[][] h = nuevosDatos(pasos, pasos, ZERO);
        for (int k = 0; k < pasos; k++) {
            M v = producto(q.get(k));
            for (int j = 0; j <= k; j++) {
                h[j][k] = q.get(j).productoFrobenius(v);
                v = v.resta(q.get(j).productoEscalar(h[j][k]));
            }
            if (k + 1 < pasos) {
                h[k + 1][k] = BigComplex.valueOf(v.normaFrobenius());
                if (cero(h[k + 1][k])) break;
                q.add(v.dividirPorEscalar(h[k + 1][k]));
            }
        }
        int m = q.size();
        M qm = ensamblarColumnas(q);
        M hm = crear(subArreglo(h, 0, m, 0, m), mathContext, tolerancia);
        return new ResultadoQR<>(qm, hm, producto(qm).resta(qm.producto(hm)).normaFrobenius(),
                qm.adjuntaHermitica().producto(qm).distanciaFrobenius(identidadInterna(m)));
    }
    public final ResultadoIterativo<M> refinamientoIterativo(MatrizCompleja b, BigDecimal tol, int maxIteraciones) {
        exigirSistemaIterativo(b, tol, maxIteraciones);
        M bm = comoEste(b), x = resolver(b);
        BigDecimal residuo = residuoAXmenosB(x, bm);
        if (residuo.compareTo(tol) <= 0) return new ResultadoIterativo<>(x, 0, residuo, true);
        for (int it = 1; it <= maxIteraciones; it++) {
            M correccion = resolver(bm.resta(producto(x)));
            x = x.suma(correccion);
            residuo = residuoAXmenosB(x, bm);
            if (residuo.compareTo(tol) <= 0) return new ResultadoIterativo<>(x, it, residuo, true);
        }
        return new ResultadoIterativo<>(x, maxIteraciones, residuo, false);
    }
    public final M precondicionarJacobi() {
        exigirCuadrada();
        BigComplex[][] d = nuevosDatos(filas(), filas(), ZERO);
        for (int i = 0; i < filas(); i++) {
            if (cero(get(i, i))) throw new DivisionPorCeroException("Diagonal nula");
            d[i][i] = get(i, i).reciprocal(mathContext);
        }
        return crear(d, mathContext, tolerancia);
    }

    /** Precondicionador ILU(0): factorización LU incompleta preservando el patrón de dispersión de A. */
    public final M precondicionarLUIncompleta() {
        exigirCuadrada();
        int n = filas();
        BigComplex[][] a = copiaDatos();
        boolean[][] patron = new boolean[n][n];
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) patron[i][j] = !cero(a[i][j]);
        for (int i = 1; i < n; i++) {
            for (int k = 0; k < i; k++) {
                if (!patron[i][k]) continue;
                if (cero(a[k][k])) throw new DivisionPorCeroException("Pivote nulo en ILU(0)");
                a[i][k] = r(a[i][k].divide(a[k][k], mathContext));
                for (int j = k + 1; j < n; j++) {
                    if (patron[i][j]) {
                        a[i][j] = r(a[i][j].subtract(a[i][k].multiply(a[k][j], mathContext), mathContext));
                    }
                }
            }
        }
        return crear(a, mathContext, tolerancia);
    }

    private void exigirSistemaIterativo(MatrizCompleja b, BigDecimal tol, int max) {
        exigirCuadrada(); mismaPolitica(b);
        if (b.filas() != filas()) throw new DimensionMatrizException("Término independiente incompatible");
        Complejos.validarTolerancia(tol);
        if (max <= 0) throw new IllegalArgumentException("Máximo de iteraciones no positivo");
    }

    public final List<List<M>> particionar(int[] cortesFilas, int[] cortesColumnas) {
        validarParticion(cortesFilas, filas()); validarParticion(cortesColumnas, columnas());
        int[] rf = limites(cortesFilas, filas()), rc = limites(cortesColumnas, columnas());
        List<List<M>> salida = new ArrayList<>();
        for (int i = 0; i + 1 < rf.length; i++) {
            List<M> filaBloques = new ArrayList<>();
            for (int j = 0; j + 1 < rc.length; j++)
                filaBloques.add(submatriz(rf[i], rf[i + 1], rc[j], rc[j + 1]));
            salida.add(List.copyOf(filaBloques));
        }
        return List.copyOf(salida);
    }

    public final M obtenerBloque(int filaDesde, int filaHasta, int columnaDesde, int columnaHasta) {
        return submatriz(filaDesde, filaHasta, columnaDesde, columnaHasta);
    }

    public final M ensamblarBloques(MatrizCompleja[][] bloques) {
        Objects.requireNonNull(bloques);
        if (bloques.length == 0 || bloques[0] == null || bloques[0].length == 0)
            throw new DimensionMatrizException("Partición vacía");
        int bc = bloques[0].length;
        int totalF = 0, totalC = 0;
        int[] altos = new int[bloques.length], anchos = new int[bc];
        for (int i = 0; i < bloques.length; i++) {
            if (bloques[i] == null || bloques[i].length != bc) throw new DimensionMatrizException("Bloques irregulares");
            altos[i] = Objects.requireNonNull(bloques[i][0]).filas();
            totalF += altos[i];
            for (int j = 0; j < bc; j++) {
                MatrizCompleja b = Objects.requireNonNull(bloques[i][j]);
                mismaPolitica(b);
                if (b.filas() != altos[i]) throw new DimensionMatrizException("Alturas de bloque incompatibles");
                if (i == 0) { anchos[j] = b.columnas(); totalC += anchos[j]; }
                else if (b.columnas() != anchos[j]) throw new DimensionMatrizException("Anchuras de bloque incompatibles");
            }
        }
        BigComplex[][] d = new BigComplex[totalF][totalC];
        int fi = 0;
        for (int bi = 0; bi < bloques.length; bi++) {
            int cj = 0;
            for (int bj = 0; bj < bc; bj++) {
                MatrizCompleja b = bloques[bi][bj];
                for (int i = 0; i < b.filas(); i++) for (int j = 0; j < b.columnas(); j++) d[fi + i][cj + j] = b.get(i, j);
                cj += b.columnas();
            }
            fi += altos[bi];
        }
        return crear(d, mathContext, tolerancia);
    }

    public final M sumaPorBloques(MatrizCompleja otra, int[] cortesFilas, int[] cortesColumnas) {
        esMatrizPorBloques(cortesFilas, cortesColumnas);
        return suma(otra);
    }
    /** Producto por bloques efectivo: A1·B1 + A2·B2 sobre la dimensión compartida partida en {@code corteComun}. */
    public final M productoPorBloques(MatrizCompleja otra, int corteComun) {
        validarProductoCompatible(otra);
        if (corteComun <= 0 || corteComun >= columnas())
            throw new DimensionMatrizException("Corte de producto por bloques inválido");
        M bm = comoEste(otra);
        M a1 = submatriz(0, filas(), 0, corteComun);
        M a2 = submatriz(0, filas(), corteComun, columnas());
        M b1 = bm.submatriz(0, corteComun, 0, bm.columnas());
        M b2 = bm.submatriz(corteComun, bm.filas(), 0, bm.columnas());
        return a1.producto(b1).suma(a2.producto(b2));
    }
    public final M traspuestaPorBloques(int[] cortesFilas, int[] cortesColumnas) {
        esMatrizPorBloques(cortesFilas, cortesColumnas); return traspuesta();
    }
    public final M adjuntaPorBloques(int[] cortesFilas, int[] cortesColumnas) {
        esMatrizPorBloques(cortesFilas, cortesColumnas); return adjuntaHermitica();
    }

    /** Eliminación gaussiana por bloques: reduce a forma triangular por bloques [A11, A12; 0, S] usando complemento de Schur. */
    public final M eliminacionGaussPorBloques(int corte) {
        M s = complementoDeSchur(corte);
        M a11 = submatriz(0, corte, 0, corte);
        M a12 = submatriz(0, corte, corte, columnas());
        M ceroBloque = crear(nuevosDatos(filas() - corte, corte, ZERO), mathContext, tolerancia);
        return ensamblarBloques(new MatrizCompleja[][]{{a11, a12}, {ceroBloque, s}});
    }
    public final M diagonalPorBloques(List<? extends MatrizCompleja> bloques) {
        if (bloques == null || bloques.isEmpty()) throw new DimensionMatrizException("Sin bloques");
        for (MatrizCompleja b : bloques) Objects.requireNonNull(b, "Un bloque no puede ser null");
        int totalF = bloques.stream().mapToInt(MatrizCompleja::filas).sum();
        int totalC = bloques.stream().mapToInt(MatrizCompleja::columnas).sum();
        BigComplex[][] d = nuevosDatos(totalF, totalC, ZERO);
        int f = 0, c = 0;
        for (MatrizCompleja b : bloques) {
            mismaPolitica(b);
            for (int i = 0; i < b.filas(); i++) for (int j = 0; j < b.columnas(); j++) d[f + i][c + j] = b.get(i, j);
            f += b.filas(); c += b.columnas();
        }
        return crear(d, mathContext, tolerancia);
    }

    /** Resolución de sistemas por bloques mediante eliminación de Schur: S·x2 = b2 - C·A⁻¹·b1, A·x1 = b1 - B·x2. */
    public final M resolverSistemaPorBloques(MatrizCompleja b, int corte) {
        exigirCuadrada();
        mismaPolitica(b);
        if (corte <= 0 || corte >= filas()) throw new DimensionMatrizException("Corte de bloque inválido");
        if (b.filas() != filas()) throw new DimensionMatrizException("Término independiente incompatible");
        M bm = comoEste(b);
        M a11 = submatriz(0, corte, 0, corte);
        M a12 = submatriz(0, corte, corte, columnas());
        M a21 = submatriz(corte, filas(), 0, corte);
        M a22 = submatriz(corte, filas(), corte, columnas());
        M b1 = bm.submatriz(0, corte, 0, bm.columnas());
        M b2 = bm.submatriz(corte, filas(), 0, bm.columnas());
        M a11Inv = a11.inversa();
        M schur = a22.resta(a21.producto(a11Inv).producto(a12));
        M rhs2 = b2.resta(a21.producto(a11Inv).producto(b1));
        M x2 = schur.resolver(rhs2);
        M x1 = a11Inv.producto(b1.resta(a12.producto(x2)));
        return x1.concatenarVertical(x2);
    }

    private static void validarParticion(int[] cortes, int limite) {
        Objects.requireNonNull(cortes);
        int previo = 0;
        for (int c : cortes) {
            if (c <= previo || c >= limite) throw new DimensionMatrizException("Cortes no crecientes o fuera de rango");
            previo = c;
        }
    }
    private static void validarTamanosBloques(int[] tamanos, int total) {
        if (tamanos == null || tamanos.length == 0 || Arrays.stream(tamanos).anyMatch(x -> x <= 0)
                || Arrays.stream(tamanos).sum() != total) throw new DimensionMatrizException("Tamaños de bloque inválidos");
    }
    private static int[] limites(int[] cortes, int limite) {
        int[] r = new int[cortes.length + 2];
        r[0] = 0; System.arraycopy(cortes, 0, r, 1, cortes.length); r[r.length - 1] = limite;
        return r;
    }

    public final M centrarColumnas() {
        BigComplex[][] d = copiaDatos();
        for (int j = 0; j < columnas(); j++) {
            BigComplex media = ZERO;
            for (int i = 0; i < filas(); i++) media = media.add(get(i, j), mathContext);
            media = media.divide(BigDecimal.valueOf(filas()), mathContext);
            for (int i = 0; i < filas(); i++) d[i][j] = get(i, j).subtract(media, mathContext);
        }
        return crear(d, mathContext, tolerancia);
    }
    public final M centrarFilas() { return traspuesta().centrarColumnas().traspuesta(); }
    public final M estandarizarColumnas() {
        M c = centrarColumnas();
        BigComplex[][] d = c.copiaDatos();
        for (int j = 0; j < columnas(); j++) {
            BigDecimal s = BigDecimal.ZERO;
            for (int i = 0; i < filas(); i++) s = s.add(c.get(i, j).absSquare(mathContext), mathContext);
            BigDecimal desv = s.divide(BigDecimal.valueOf(Math.max(1, filas() - 1)), mathContext).sqrt(mathContext);
            if (desv.compareTo(tolerancia) <= 0) throw new DivisionPorCeroException("Columna constante");
            for (int i = 0; i < filas(); i++) d[i][j] = d[i][j].divide(desv, mathContext);
        }
        return crear(d, mathContext, tolerancia);
    }
    public final M matrizCovarianza() {
        if (filas() < 2) throw new DimensionMatrizException("Covarianza requiere dos observaciones");
        M c = centrarColumnas();
        return c.adjuntaHermitica().producto(c).dividirPorEscalar(BigDecimal.valueOf(filas() - 1L));
    }
    public final M matrizDispersion() { M c = centrarColumnas(); return c.adjuntaHermitica().producto(c); }
    public final M matrizCorrelacion() {
        if (filas() < 2) throw new DimensionMatrizException("Correlación requiere al menos dos observaciones");
        M z = estandarizarColumnas();
        return z.adjuntaHermitica().producto(z).dividirPorEscalar(BigDecimal.valueOf(filas() - 1L));
    }
    public final ResultadoDiagonalizacion<M> PCA() { return matrizCovarianza().diagonalizacionUnitaria(); }
    public final M blanqueamiento() {
        ResultadoDiagonalizacion<M> pca = PCA();
        M invSqrt = pca.d().mapPosicional((i, j, z) -> i == j
                ? (cero(z) ? ZERO : BigComplexMath.sqrt(z, mathContext).reciprocal(mathContext)) : ZERO);
        return centrarColumnas().producto(pca.p()).producto(invSqrt);
    }
    public final M regresionMinimosCuadrados(MatrizCompleja y) { return minimosCuadrados(y); }
    public final M matrizSombrero() { return producto(pseudoinversaMoorePenrose()); }

    public final M matrizConfusion(int[] reales, int[] predichos, int clases) {
        if (reales == null || predichos == null || reales.length != predichos.length || clases <= 0)
            throw new DimensionMatrizException("Etiquetas inválidas");
        BigComplex[][] d = nuevosDatos(clases, clases, ZERO);
        for (int i = 0; i < reales.length; i++) {
            if (reales[i] < 0 || reales[i] >= clases || predichos[i] < 0 || predichos[i] >= clases)
                throw new IndiceMatrizException("Clase fuera de rango");
            d[reales[i]][predichos[i]] = d[reales[i]][predichos[i]].add(ONE);
        }
        return crear(d, mathContext, tolerancia);
    }

    public final M matrizGrados() {
        exigirAdyacencia();
        BigComplex[][] d = nuevosDatos(filas(), filas(), ZERO);
        for (int i = 0; i < filas(); i++) {
            BigComplex s = ZERO;
            for (int j = 0; j < columnas(); j++) s = s.add(get(i, j), mathContext);
            d[i][i] = s;
        }
        return crear(d, mathContext, tolerancia);
    }
    public final M laplaciana() { return matrizGrados().resta(this); }
    public final M laplacianaNormalizada() {
        exigirAdyacencia();
        if (!esSimetrica()) throw new OperacionNoDefinidaException("La laplaciana simétrica normalizada exige grafo no dirigido (matriz simétrica)");
        M d = matrizGrados();
        BigComplex[][] inv = nuevosDatos(filas(), filas(), ZERO);
        for (int i = 0; i < filas(); i++)
            if (!cero(d.get(i, i))) inv[i][i] = BigComplexMath.sqrt(d.get(i, i), mathContext).reciprocal(mathContext);
        M di = crear(inv, mathContext, tolerancia);
        return identidadInterna(filas()).resta(di.producto(this).producto(di));
    }
    public final M numeroDeRecorridos(int longitud) {
        return numeroDeRecorridos(BigInteger.valueOf(longitud));
    }
    public final M numeroDeRecorridos(BigInteger longitud) {
        Objects.requireNonNull(longitud, "La longitud no puede ser null");
        if (longitud.signum() < 0) throw new IllegalArgumentException("Longitud negativa");
        exigirAdyacencia();
        return potencia(longitud);
    }
    public final boolean[][] clausuraTransitivaBooleana() {
        exigirAdyacencia();
        boolean[][] r = new boolean[filas()][filas()];
        for (int i = 0; i < filas(); i++) for (int j = 0; j < filas(); j++) r[i][j] = i == j || !cero(get(i, j));
        for (int k = 0; k < filas(); k++) for (int i = 0; i < filas(); i++) for (int j = 0; j < filas(); j++)
            r[i][j] |= r[i][k] && r[k][j];
        return r;
    }
    public final boolean esGrafoConexo() { return componentesConexas().size() == 1; }
    public final List<List<Integer>> componentesConexas() {
        exigirAdyacencia();
        boolean[] visto = new boolean[filas()];
        List<List<Integer>> comps = new ArrayList<>();
        for (int s = 0; s < filas(); s++) if (!visto[s]) {
            List<Integer> comp = new ArrayList<>(), cola = new ArrayList<>(); cola.add(s); visto[s] = true;
            for (int p = 0; p < cola.size(); p++) {
                int i = cola.get(p); comp.add(i);
                for (int j = 0; j < filas(); j++) if (!visto[j] && (!cero(get(i, j)) || !cero(get(j, i)))) {
                    visto[j] = true; cola.add(j);
                }
            }
            comps.add(List.copyOf(comp));
        }
        return List.copyOf(comps);
    }
    private void exigirAdyacencia() {
        exigirCuadrada();
        if (!esNoNegativa()) throw new OperacionNoDefinidaException("La adyacencia debe ser real no negativa");
    }

    public final M distribuirTrasPasos(BigComplex[] distribucionFila, int pasos) {
        return distribuirTrasPasos(distribucionFila, BigInteger.valueOf(pasos));
    }
    public final M distribuirTrasPasos(BigComplex[] distribucionFila, BigInteger pasos) {
        if (!esMatrizDeTransicion()) throw new OperacionNoDefinidaException("Se requiere matriz de transición");
        Objects.requireNonNull(pasos, "El número de pasos no puede ser null");
        if (pasos.signum() < 0) throw new IllegalArgumentException("El número de pasos no puede ser negativo");
        Objects.requireNonNull(distribucionFila, "La distribución inicial no puede ser null");
        if (distribucionFila.length != filas()) throw new DimensionMatrizException("Longitud de distribución incompatible");
        BigDecimal suma = BigDecimal.ZERO;
        for (BigComplex z : distribucionFila) {
            Objects.requireNonNull(z, "Un elemento de la distribución no puede ser null");
            if (!cero(BigComplex.valueOf(z.im)) || z.re.compareTo(tolerancia.negate()) < 0)
                throw new OperacionNoDefinidaException("La distribución de probabilidad debe ser real no negativa");
            suma = suma.add(z.re, mathContext);
        }
        if (suma.subtract(BigDecimal.ONE, mathContext).abs().compareTo(tolerancia.multiply(BigDecimal.valueOf(100), mathContext)) > 0)
            throw new OperacionNoDefinidaException("La distribución inicial debe sumar 1");
        BigComplex[] r = potencia(pasos).vectorFilaPorMatriz(distribucionFila);
        return crear(new BigComplex[][]{r}, mathContext, tolerancia);
    }
    public final M distribucionEstacionaria() {
        if (!esMatrizDeTransicion()) throw new OperacionNoDefinidaException("Se requiere matriz de transición");
        if (filas() == 1) return crear(new BigComplex[][]{{ONE}}, mathContext, tolerancia);
        M sistema = traspuesta().resta(identidadInterna(filas()));
        BigComplex[][] filaUnos = new BigComplex[1][filas()]; Arrays.fill(filaUnos[0], ONE);
        M a = sistema.eliminarFila(filas() - 1).concatenarVertical(crear(filaUnos, mathContext, tolerancia));
        BigComplex[][] b = nuevosDatos(filas(), 1, ZERO); b[filas() - 1][0] = ONE;
        return a.resolver(crear(b, mathContext, tolerancia)).traspuesta();
    }
    public final boolean esCadenaRegular() {
        if (!esMatrizDeTransicion()) return false;
        M p = comoEste(this);
        for (int k = 1; k <= filas() * filas(); k++) {
            if (p.esPositivaPorEntradas()) return true;
            p = p.producto(this);
        }
        return false;
    }

    public final M vectorizarPorColumnas() {
        BigComplex[][] d = new BigComplex[filas() * columnas()][1];
        int k = 0;
        for (int j = 0; j < columnas(); j++) for (int i = 0; i < filas(); i++) d[k++][0] = get(i, j);
        return crear(d, mathContext, tolerancia);
    }
    public final M vectorizarPorFilas() {
        BigComplex[][] d = new BigComplex[filas() * columnas()][1];
        int k = 0;
        for (int i = 0; i < filas(); i++) for (int j = 0; j < columnas(); j++) d[k++][0] = get(i, j);
        return crear(d, mathContext, tolerancia);
    }
    public final M desvectorizar(int nuevasFilas, int nuevasColumnas, boolean porColumnas) {
        if (nuevasFilas <= 0 || nuevasColumnas <= 0 || columnas() != 1
                || (long) nuevasFilas * nuevasColumnas != filas())
            throw new DimensionMatrizException("Vector y forma incompatibles");
        BigComplex[][] d = new BigComplex[nuevasFilas][nuevasColumnas];
        int k = 0;
        if (porColumnas) for (int j = 0; j < nuevasColumnas; j++) for (int i = 0; i < nuevasFilas; i++) d[i][j] = get(k++, 0);
        else for (int i = 0; i < nuevasFilas; i++) for (int j = 0; j < nuevasColumnas; j++) d[i][j] = get(k++, 0);
        return crear(d, mathContext, tolerancia);
    }
    public final M desvectorizar(BigInteger nuevasFilas, BigInteger nuevasColumnas, boolean porColumnas) {
        return desvectorizar(exactIntDimension(nuevasFilas, "nuevasFilas"),
                exactIntDimension(nuevasColumnas, "nuevasColumnas"), porColumnas);
    }
    public final M sumaKronecker(MatrizCompleja b) {
        exigirCuadrada();
        M bm = comoEste(b); bm.exigirCuadrada();
        return productoKronecker(bm.identidadInterna(bm.filas())).suma(identidadInterna(filas()).productoKronecker(bm));
    }
    public final boolean verificarIdentidadVecAXB(MatrizCompleja x, MatrizCompleja b) {
        M xm = comoEste(x), bm = comoEste(b);
        M izquierda = producto(xm).producto(bm).vectorizarPorColumnas();
        M derecha = bm.traspuesta().productoKronecker(this).producto(xm.vectorizarPorColumnas());
        return izquierda.aproximadamenteIgual(derecha, tolerancia);
    }
    public final M reshape(int nuevasFilas, int nuevasColumnas) {
        if (nuevasFilas <= 0 || nuevasColumnas <= 0
                || (long) nuevasFilas * nuevasColumnas != (long) filas() * columnas())
            throw new DimensionMatrizException("Número de elementos distinto o dimensiones no positivas");
        return vectorizarPorFilas().desvectorizar(nuevasFilas, nuevasColumnas, false);
    }
    public final M reshape(BigInteger nuevasFilas, BigInteger nuevasColumnas) {
        return reshape(exactIntDimension(nuevasFilas, "nuevasFilas"),
                exactIntDimension(nuevasColumnas, "nuevasColumnas"));
    }
    public final BigComplex[] flatten() {
        BigComplex[] salida = new BigComplex[filas() * columnas()];
        int k = 0;
        for (int i = 0; i < filas(); i++) for (int j = 0; j < columnas(); j++) salida[k++] = get(i, j);
        return salida;
    }
    public final M permutarIndices(int[] permutacionFilas, int[] permutacionColumnas) {
        validarPermutacion(permutacionFilas, filas()); validarPermutacion(permutacionColumnas, columnas());
        return extraerFilas(permutacionFilas).extraerColumnas(permutacionColumnas);
    }
    private static void validarPermutacion(int[] p, int n) {
        if (p == null || p.length != n || Arrays.stream(p).distinct().count() != n
                || Arrays.stream(p).anyMatch(x -> x < 0 || x >= n)) throw new DimensionMatrizException("Permutación inválida");
    }

    public final boolean verificarInversa(MatrizCompleja candidata, BigDecimal tol) {
        Complejos.validarTolerancia(tol);
        M c = comoEste(candidata);
        if (!esCuadrada() || !c.esCuadrada() || c.filas() != filas()) return false;
        M id = identidadInterna(filas());
        return producto(c).aproximadamenteIgual(id, tol) && c.producto(this).aproximadamenteIgual(id, tol);
    }
    public final boolean verificarLU(ResultadoLU<M> lu, BigDecimal tol) {
        Objects.requireNonNull(lu, "El resultado LU no puede ser null");
        Complejos.validarTolerancia(tol);
        if (!esCuadrada()) return false;
        M p = lu.p(), l = lu.l(), u = lu.u();
        if (p.filas() != filas() || p.columnas() != filas() || l.filas() != filas() || l.columnas() != filas()
                || u.filas() != filas() || u.columnas() != filas()) return false;
        if (!p.esMatrizDePermutacion()) return false;
        if (!esTriangularInferiorAprox(l, tol, true) || !esTriangularSuperiorAprox(u, tol)) return false;
        return p.producto(this).aproximadamenteIgual(l.producto(u), tol);
    }
    public final boolean verificarQR(ResultadoQR<M> qr, BigDecimal tol) {
        Objects.requireNonNull(qr, "El resultado QR no puede ser null");
        Complejos.validarTolerancia(tol);
        M q = qr.q(), rr = qr.r();
        if (q.filas() != filas() || rr.columnas() != columnas() || q.columnas() != rr.filas()) return false;
        if (!esTriangularSuperiorAprox(rr, tol)) return false;
        return aproximadamenteIgual(q.producto(rr), tol)
                && q.adjuntaHermitica().producto(q).aproximadamenteIgual(identidadInterna(q.columnas()), tol);
    }
    public final boolean verificarCholesky(ResultadoLU<M> ch, BigDecimal tol) {
        Objects.requireNonNull(ch, "El resultado Cholesky no puede ser null");
        Complejos.validarTolerancia(tol);
        if (!esCuadrada()) return false;
        M l = ch.l();
        if (l.filas() != filas() || l.columnas() != filas()) return false;
        if (!esTriangularInferiorAprox(l, tol, false)) return false;
        for (int i = 0; i < filas(); i++) {
            BigComplex z = l.get(i, i);
            if (z.im.abs().compareTo(tol) > 0 || z.re.compareTo(tol.negate()) <= 0) return false;
        }
        return aproximadamenteIgual(l.producto(l.adjuntaHermitica()), tol);
    }
    public final boolean verificarSVD(ResultadoSVD<M> svd, BigDecimal tol) {
        Objects.requireNonNull(svd, "El resultado SVD no puede ser null");
        Complejos.validarTolerancia(tol);
        M u = svd.u(), s = svd.sigma(), v = svd.v();
        if (u.filas() != filas() || v.filas() != columnas() || u.columnas() != s.filas() || s.columnas() != v.columnas())
            return false;
        if (!u.adjuntaHermitica().producto(u).aproximadamenteIgual(identidadInterna(u.columnas()), tol)) return false;
        if (!v.adjuntaHermitica().producto(v).aproximadamenteIgual(identidadInterna(v.columnas()), tol)) return false;
        for (int i = 0; i < s.filas(); i++) {
            for (int j = 0; j < s.columnas(); j++) {
                BigComplex z = s.get(i, j);
                if (i != j && z.abs(mathContext).compareTo(tol) > 0) return false;
                if (i == j && (z.im.abs().compareTo(tol) > 0 || z.re.compareTo(tol.negate()) < 0)) return false;
            }
        }
        return aproximadamenteIgual(u.producto(s).producto(v.adjuntaHermitica()), tol);
    }
    public final boolean verificarDiagonalizacion(ResultadoDiagonalizacion<M> d, BigDecimal tol) {
        Objects.requireNonNull(d, "El resultado de diagonalización no puede ser null");
        Complejos.validarTolerancia(tol);
        if (!esCuadrada()) return false;
        M p = d.p(), diag = d.d(), pi = d.inversaP();
        if (p.filas() != filas() || p.columnas() != filas() || diag.filas() != filas() || diag.columnas() != filas()
                || pi.filas() != filas() || pi.columnas() != filas()) return false;
        for (int i = 0; i < filas(); i++) {
            for (int j = 0; j < filas(); j++) {
                if (i != j && diag.get(i, j).abs(mathContext).compareTo(tol) > 0) return false;
            }
        }
        return p.producto(pi).aproximadamenteIgual(identidadInterna(filas()), tol)
                && aproximadamenteIgual(p.producto(diag).producto(pi), tol);
    }
    public final boolean verificarSchur(ResultadoQR<M> schur, BigDecimal tol) {
        Objects.requireNonNull(schur, "El resultado de Schur no puede ser null");
        Complejos.validarTolerancia(tol);
        if (!esCuadrada()) return false;
        M q = schur.q(), t = schur.r();
        if (q.filas() != filas() || q.columnas() != filas() || t.filas() != filas() || t.columnas() != filas()) return false;
        if (!q.esUnitariaAproximadamente(tol) || !esTriangularSuperiorAprox(t, tol)) return false;
        return aproximadamenteIgual(q.producto(t).producto(q.adjuntaHermitica()), tol);
    }
    public final boolean verificarFormaJordan(ResultadoDiagonalizacion<M> jordan, BigDecimal tol) {
        Objects.requireNonNull(jordan, "El resultado de Jordan no puede ser null");
        Complejos.validarTolerancia(tol);
        if (!esCuadrada()) return false;
        M p = jordan.p(), jMat = jordan.d(), pi = jordan.inversaP();
        if (p.filas() != filas() || p.columnas() != filas() || jMat.filas() != filas() || jMat.columnas() != filas()
                || pi.filas() != filas() || pi.columnas() != filas()) return false;
        for (int i = 0; i < filas(); i++) {
            for (int j = 0; j < filas(); j++) {
                if (i == j) continue;
                BigComplex z = jMat.get(i, j);
                if (j == i + 1) {
                    boolean esCero = z.abs(mathContext).compareTo(tol) <= 0;
                    boolean esUno = z.subtract(ONE, mathContext).abs(mathContext).compareTo(tol) <= 0;
                    if (!esCero && !esUno) return false;
                } else if (z.abs(mathContext).compareTo(tol) > 0) {
                    return false;
                }
            }
        }
        return p.producto(pi).aproximadamenteIgual(identidadInterna(filas()), tol)
                && aproximadamenteIgual(p.producto(jMat).producto(pi), tol);
    }
    public final boolean verificarPseudoinversa(MatrizCompleja p, BigDecimal tol) {
        Complejos.validarTolerancia(tol);
        M pm = comoEste(p);
        if (pm.filas() != columnas() || pm.columnas() != filas()) return false;
        M ap = producto(pm), pa = pm.producto(this);
        return ap.producto(this).aproximadamenteIgual(this, tol)
                && pa.producto(pm).aproximadamenteIgual(pm, tol)
                && ap.aproximadamenteIgual(ap.adjuntaHermitica(), tol)
                && pa.aproximadamenteIgual(pa.adjuntaHermitica(), tol);
    }
    public final boolean verificarSolucionSistema(MatrizCompleja x, MatrizCompleja b, BigDecimal tol) {
        Complejos.validarTolerancia(tol);
        M xm = comoEste(x), bm = comoEste(b);
        if (xm.filas() != columnas() || bm.filas() != filas() || xm.columnas() != bm.columnas()) return false;
        return producto(xm).aproximadamenteIgual(bm, tol);
    }
    public final boolean verificarAutopar(BigComplex lambda, MatrizCompleja v, BigDecimal tol) {
        Objects.requireNonNull(lambda, "El autovalor no puede ser null");
        Complejos.validarTolerancia(tol);
        M vm = comoEste(v);
        if (!esCuadrada() || vm.filas() != filas() || vm.columnas() != 1) return false;
        if (vm.normaFrobenius().compareTo(tol) <= 0) return false;
        return producto(vm).aproximadamenteIgual(vm.productoEscalar(lambda), tol);
    }
    public final boolean verificarProyector(BigDecimal tol) {
        Complejos.validarTolerancia(tol);
        return esCuadrada() && potencia(2).aproximadamenteIgual(this, tol);
    }
    public final boolean verificarUnitaria(BigDecimal tol) { return esUnitariaAproximadamente(tol); }
    public final boolean verificarHermitica(BigDecimal tol) {
        Complejos.validarTolerancia(tol);
        return esCuadrada() && aproximadamenteIgual(adjuntaHermitica(), tol);
    }
    public final boolean verificarCayleyHamilton(BigDecimal tol) {
        exigirCuadrada();
        Complejos.validarTolerancia(tol);
        return evaluarPolinomio(coeficientesPolinomioCaracteristico()).normaFrobenius().compareTo(tol) <= 0;
    }

    private boolean esTriangularInferiorAprox(M mat, BigDecimal tol, boolean unitariaDiagonal) {
        for (int i = 0; i < mat.filas(); i++) {
            for (int j = 0; j < mat.columnas(); j++) {
                if (j > i && mat.get(i, j).abs(mathContext).compareTo(tol) > 0) return false;
                if (unitariaDiagonal && i == j && mat.get(i, j).subtract(ONE, mathContext).abs(mathContext).compareTo(tol) > 0)
                    return false;
            }
        }
        return true;
    }

    private boolean esTriangularSuperiorAprox(M mat, BigDecimal tol) {
        for (int i = 0; i < mat.filas(); i++) {
            for (int j = 0; j < Math.min(i, mat.columnas()); j++) {
                if (mat.get(i, j).abs(mathContext).compareTo(tol) > 0) return false;
            }
        }
        return true;
    }

    public final BigDecimal residuoAXmenosB(MatrizCompleja x, MatrizCompleja b) {
        return producto(x).resta(b).normaFrobenius();
    }
    public final BigDecimal errorReconstruccion(MatrizCompleja reconstruida) {
        return distanciaFrobenius(reconstruida);
    }

    public final M derivarElementoAElemento(UnaryOperator<BigComplex> derivada) { return map(derivada); }
    public final M integrarElementoAElemento(UnaryOperator<BigComplex> primitiva) { return map(primitiva); }
    public final M diferencialDeProducto(MatrizCompleja dA, MatrizCompleja b, MatrizCompleja dB) {
        mismasDimensiones(dA);
        validarProductoCompatible(b);
        M da = comoEste(dA), bm = comoEste(b), db = comoEste(dB);
        bm.mismasDimensiones(db);
        return da.producto(bm).suma(producto(db));
    }
    public final M diferencialDeInversa(MatrizCompleja dA) {
        exigirCuadrada();
        mismasDimensiones(dA);
        M inv = inversa();
        return inv.producto(dA).producto(inv).opuesta();
    }
    /** Diferencial del determinante mediante la fórmula de Jacobi: tr(adj(A) · dA), válida también para A singular. */
    public final BigComplex diferencialDeDeterminante(MatrizCompleja dA) {
        exigirCuadrada();
        mismasDimensiones(dA);
        return adjuntaClasica().producto(dA).traza();
    }
    public final M gradienteDeTraza() { exigirCuadrada(); return identidadInterna(filas()); }
    public final M gradienteFormaCuadratica(BigComplex[] x) {
        exigirCuadrada();
        Objects.requireNonNull(x, "El vector x no puede ser null");
        if (x.length != filas()) throw new DimensionMatrizException("Vector incompatible");
        BigComplex[][] d = new BigComplex[filas()][filas()];
        for (int i = 0; i < filas(); i++) {
            BigComplex xi = Objects.requireNonNull(x[i], "Elemento nulo en vector x");
            for (int j = 0; j < filas(); j++) {
                BigComplex xj = Objects.requireNonNull(x[j], "Elemento nulo en vector x");
                d[i][j] = r(xi.conjugate().multiply(xj, mathContext));
            }
        }
        return crear(d, mathContext, tolerancia);
    }
    public final M jacobiano(UnaryOperator<BigComplex> derivada) { return derivarElementoAElemento(derivada); }
    public final M hessiano(UnaryOperator<BigComplex> segundaDerivada) { return map(segundaDerivada); }

    public final M derivadaNumerica(java.util.function.Function<BigDecimal, ? extends MatrizCompleja> funcion,
                                    BigDecimal punto, BigDecimal paso) {
        Objects.requireNonNull(funcion); Objects.requireNonNull(punto); Objects.requireNonNull(paso);
        if (paso.signum() == 0) throw new DivisionPorCeroException("Paso nulo");
        M mas = comoEste(funcion.apply(punto.add(paso, mathContext)));
        M menos = comoEste(funcion.apply(punto.subtract(paso, mathContext)));
        return mas.resta(menos).dividirPorEscalar(paso.multiply(BigDecimal.TWO, mathContext));
    }
    public final M integralNumerica(java.util.function.Function<BigDecimal, ? extends MatrizCompleja> funcion,
                                   BigDecimal a, BigDecimal b, int intervalos) {
        Objects.requireNonNull(funcion, "La función no puede ser null");
        Objects.requireNonNull(a, "El límite inferior no puede ser null");
        Objects.requireNonNull(b, "El límite superior no puede ser null");
        if (intervalos <= 0) throw new IllegalArgumentException("Intervalos no positivos");
        BigDecimal h = b.subtract(a, mathContext).divide(BigDecimal.valueOf(intervalos), mathContext);
        M suma = comoEste(funcion.apply(a)).suma(comoEste(funcion.apply(b))).dividirPorEscalar(BigDecimal.TWO);
        for (int i = 1; i < intervalos; i++) suma = suma.suma(comoEste(funcion.apply(a.add(h.multiply(BigDecimal.valueOf(i)), mathContext))));
        return suma.productoEscalar(h);
    }

    public final String formato(int escala) {
        if (escala < 0) throw new IllegalArgumentException("Escala negativa");
        StringBuilder sb = new StringBuilder();
        for (int i = 0; i < filas(); i++) {
            sb.append('[');
            for (int j = 0; j < columnas(); j++) {
                if (j > 0) sb.append(", ");
                BigComplex z = get(i, j);
                sb.append(z.re.setScale(escala, RoundingMode.HALF_EVEN));
                if (z.im.signum() >= 0) sb.append('+');
                sb.append(z.im.setScale(escala, RoundingMode.HALF_EVEN)).append('i');
            }
            sb.append(']');
            if (i + 1 < filas()) sb.append(System.lineSeparator());
        }
        return sb.toString();
    }
    public final String serializar() {
        StringBuilder sb = new StringBuilder(filas() + "x" + columnas() + ":");
        for (int i = 0; i < filas(); i++) for (int j = 0; j < columnas(); j++) {
            if (i != 0 || j != 0) sb.append(';');
            sb.append(get(i, j).re.toPlainString()).append(',').append(get(i, j).im.toPlainString());
        }
        return sb.toString();
    }

    @Override public final boolean equals(Object objeto) {
        return objeto instanceof MatrizCompleja otra && igualExacta(otra);
    }
    @Override public final int hashCode() {
        int h = Objects.hash(filas(), columnas());
        for (int i = 0; i < filas(); i++) for (int j = 0; j < columnas(); j++) h = 31 * h + get(i, j).hashCode();
        return h;
    }
    @Override public final String toString() { return formato(Math.min(8, mathContext.getPrecision())); }
}
