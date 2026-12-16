package dispersa;

import ch.obermuhlner.math.big.BigComplex;
import comun.Complejos;
import comun.MatrizCompleja;
import comun.excepciones.DimensionMatrizException;
import comun.excepciones.DivisionPorCeroException;
import comun.excepciones.IndiceMatrizException;
import comun.excepciones.MatrizNoCuadradaException;
import comun.excepciones.OperacionNoDefinidaException;

import java.math.BigDecimal;
import java.math.BigInteger;
import java.math.MathContext;
import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.Map;
import java.util.Objects;
import java.util.TreeMap;

import static comun.Complejos.ONE;
import static comun.Complejos.ZERO;

/**
 * Matriz compleja inmutable indexada nativamente con {@link BigInteger} y
 * almacenamiento disperso afín ({@code M = diagonalBase · I + deltas}).
 * Permite representar y operar con matrices cuyas dimensiones superan
 * ampliamente {@link Integer#MAX_VALUE} (p. ej. 10^50 × 10^50) en memoria O(nnz).
 */
public final class Matriz implements MatrizCompleja {
    /** Coordenada inmutable con índices de precisión arbitraria. */
    public record Coordenada(BigInteger fila, BigInteger columna) {
        public Coordenada {
            Objects.requireNonNull(fila, "La fila no puede ser null");
            Objects.requireNonNull(columna, "La columna no puede ser null");
        }
    }

    private static final BigInteger MAX_INT = BigInteger.valueOf(Integer.MAX_VALUE);

    private final BigInteger filas;
    private final BigInteger columnas;
    private final BigComplex diagonalBase;
    private final Map<BigInteger, Map<BigInteger, BigComplex>> deltas;
    private final MathContext mathContext;
    private final BigDecimal tolerancia;

    public Matriz(BigInteger filas, BigInteger columnas) {
        this(filas, columnas, ZERO, Map.of(), Complejos.CONTEXTO_DEFECTO, Complejos.TOLERANCIA_DEFECTO);
    }

    public Matriz(int filas, int columnas) {
        this(BigInteger.valueOf(filas), BigInteger.valueOf(columnas));
    }

    public Matriz(BigInteger filas, BigInteger columnas, MathContext mathContext, BigDecimal tolerancia) {
        this(filas, columnas, ZERO, Map.of(), mathContext, tolerancia);
    }

    public Matriz(MatrizCompleja origen) {
        this(Objects.requireNonNull(origen, "La matriz origen no puede ser null"),
                origen.mathContext(), origen.tolerancia());
    }

    public Matriz(MatrizCompleja origen, MathContext mathContext, BigDecimal tolerancia) {
        Objects.requireNonNull(origen, "La matriz origen no puede ser null");
        this.mathContext = validarContexto(mathContext);
        Complejos.validarTolerancia(tolerancia);
        this.tolerancia = tolerancia;
        this.filas = origen.filasBig();
        this.columnas = origen.columnasBig();
        if (origen instanceof Matriz d) {
            this.diagonalBase = d.diagonalBase.round(mathContext);
            this.deltas = congelar(copiarMutable(d.deltas, mathContext, tolerancia));
        } else {
            this.diagonalBase = ZERO;
            int f = origen.filas(), c = origen.columnas();
            Map<BigInteger, Map<BigInteger, BigComplex>> mapa = new TreeMap<>();
            for (int i = 0; i < f; i++) {
                BigInteger bi = BigInteger.valueOf(i);
                for (int j = 0; j < c; j++) {
                    BigComplex z = origen.get(i, j).round(mathContext);
                    if (!Complejos.esCero(z, tolerancia, mathContext)) {
                        mapa.computeIfAbsent(bi, k -> new TreeMap<>()).put(BigInteger.valueOf(j), z);
                    }
                }
            }
            this.deltas = congelar(mapa);
        }
    }

    private Matriz(BigInteger filas, BigInteger columnas, BigComplex diagonalBase,
                   Map<BigInteger, Map<BigInteger, BigComplex>> deltas,
                   MathContext mathContext, BigDecimal tolerancia) {
        Objects.requireNonNull(filas, "El número de filas no puede ser null");
        Objects.requireNonNull(columnas, "El número de columnas no puede ser null");
        if (filas.signum() <= 0 || columnas.signum() <= 0) {
            throw new DimensionMatrizException("Las dimensiones deben ser positivas: " + filas + "x" + columnas);
        }
        this.mathContext = validarContexto(mathContext);
        Complejos.validarTolerancia(tolerancia);
        this.tolerancia = tolerancia;
        this.filas = filas;
        this.columnas = columnas;
        BigComplex db = Objects.requireNonNull(diagonalBase, "La base diagonal no puede ser null").round(mathContext);
        if (!filas.equals(columnas) && !Complejos.esCero(db, tolerancia, mathContext)) {
            throw new MatrizNoCuadradaException("La componente diagonal implícita exige matriz cuadrada");
        }
        this.diagonalBase = Complejos.esCero(db, tolerancia, mathContext) ? ZERO : db;
        this.deltas = congelar(deltas);
    }

    public static Matriz cero(BigInteger filas, BigInteger columnas) {
        return new Matriz(filas, columnas);
    }

    public static Matriz cero(BigInteger filas, BigInteger columnas, MathContext mathContext, BigDecimal tolerancia) {
        return new Matriz(filas, columnas, mathContext, tolerancia);
    }

    public static Matriz identidad(BigInteger orden) {
        return escalar(orden, ONE, Complejos.CONTEXTO_DEFECTO, Complejos.TOLERANCIA_DEFECTO);
    }

    public static Matriz identidad(BigInteger orden, MathContext mathContext, BigDecimal tolerancia) {
        return escalar(orden, ONE, mathContext, tolerancia);
    }

    public static Matriz escalar(BigInteger orden, BigComplex valor) {
        return escalar(orden, valor, Complejos.CONTEXTO_DEFECTO, Complejos.TOLERANCIA_DEFECTO);
    }

    public static Matriz escalar(BigInteger orden, BigComplex valor, MathContext mathContext, BigDecimal tolerancia) {
        Objects.requireNonNull(orden, "El orden no puede ser null");
        if (orden.signum() <= 0) throw new DimensionMatrizException("El orden debe ser positivo: " + orden);
        return new Matriz(orden, orden, Objects.requireNonNull(valor, "El valor escalar no puede ser null"),
                Map.of(), mathContext, tolerancia);
    }

    public static Matriz desdeEntradas(BigInteger filas, BigInteger columnas, Map<Coordenada, BigComplex> entradas) {
        return desdeEntradas(filas, columnas, entradas, Complejos.CONTEXTO_DEFECTO, Complejos.TOLERANCIA_DEFECTO);
    }

    public static Matriz desdeEntradas(BigInteger filas, BigInteger columnas, Map<Coordenada, BigComplex> entradas,
                                       MathContext mathContext, BigDecimal tolerancia) {
        Objects.requireNonNull(filas, "Las filas no pueden ser null");
        Objects.requireNonNull(columnas, "Las columnas no pueden ser null");
        Objects.requireNonNull(entradas, "Las entradas no pueden ser null");
        validarContexto(mathContext);
        Complejos.validarTolerancia(tolerancia);
        if (filas.signum() <= 0 || columnas.signum() <= 0) {
            throw new DimensionMatrizException("Dimensiones inválidas: " + filas + "x" + columnas);
        }
        Map<BigInteger, Map<BigInteger, BigComplex>> mapa = new TreeMap<>();
        for (Map.Entry<Coordenada, BigComplex> e : entradas.entrySet()) {
            Coordenada c = Objects.requireNonNull(e.getKey(), "Una coordenada no puede ser null");
            validarIndiceEn(c.fila(), c.columna(), filas, columnas);
            BigComplex v = Objects.requireNonNull(e.getValue(), "Un valor no puede ser null").round(mathContext);
            if (!Complejos.esCero(v, tolerancia, mathContext)) {
                mapa.computeIfAbsent(c.fila(), k -> new TreeMap<>()).put(c.columna(), v);
            }
        }
        return new Matriz(filas, columnas, ZERO, mapa, mathContext, tolerancia);
    }

    /** Inserta un bloque denso dentro de una matriz gigante en el desplazamiento {@code (filaInicio, columnaInicio)}. */
    public static Matriz desdeBloqueEn(BigInteger filas, BigInteger columnas,
                                       BigInteger filaInicio, BigInteger columnaInicio, MatrizCompleja bloque) {
        Objects.requireNonNull(filas, "Las filas no pueden ser null");
        Objects.requireNonNull(columnas, "Las columnas no pueden ser null");
        Objects.requireNonNull(filaInicio, "filaInicio no puede ser null");
        Objects.requireNonNull(columnaInicio, "columnaInicio no puede ser null");
        Objects.requireNonNull(bloque, "El bloque no puede ser null");
        if (filaInicio.signum() < 0 || columnaInicio.signum() < 0
                || filaInicio.add(bloque.filasBig()).compareTo(filas) > 0
                || columnaInicio.add(bloque.columnasBig()).compareTo(columnas) > 0) {
            throw new IndiceMatrizException("El bloque excede las dimensiones de destino");
        }
        Map<BigInteger, Map<BigInteger, BigComplex>> mapa = new TreeMap<>();
        int bf = bloque.filas(), bc = bloque.columnas();
        MathContext mc = bloque.mathContext();
        BigDecimal tol = bloque.tolerancia();
        for (int i = 0; i < bf; i++) {
            BigInteger fi = filaInicio.add(BigInteger.valueOf(i));
            for (int j = 0; j < bc; j++) {
                BigComplex z = bloque.get(i, j).round(mc);
                if (!Complejos.esCero(z, tol, mc)) {
                    mapa.computeIfAbsent(fi, k -> new TreeMap<>())
                            .put(columnaInicio.add(BigInteger.valueOf(j)), z);
                }
            }
        }
        return new Matriz(filas, columnas, ZERO, mapa, mc, tol);
    }

    @Override public BigInteger filasBig() { return filas; }
    @Override public BigInteger columnasBig() { return columnas; }
    public BigInteger getFilasBig() { return filas; }
    public BigInteger getColumnasBig() { return columnas; }
    @Override public BigInteger numeroElementosBig() { return filas.multiply(columnas); }

    @Override public int filas() { return exactInt(filas, "filas"); }
    @Override public int columnas() { return exactInt(columnas, "columnas"); }
    public int getFilas() { return filas(); }
    public int getColumnas() { return columnas(); }
    @Override public MathContext mathContext() { return mathContext; }
    @Override public BigDecimal tolerancia() { return tolerancia; }
    public boolean esCuadrada() { return filas.equals(columnas); }
    public boolean esRectangular() { return !filas.equals(columnas); }

    @Override public BigComplex get(int fila, int columna) {
        return get(BigInteger.valueOf(fila), BigInteger.valueOf(columna));
    }

    @Override public BigComplex get(BigInteger fila, BigInteger columna) {
        validarIndiceEn(fila, columna, filas, columnas);
        BigComplex base = fila.equals(columna) ? diagonalBase : ZERO;
        Map<BigInteger, BigComplex> f = deltas.get(fila);
        BigComplex d = f == null ? null : f.get(columna);
        return d == null ? base : r(base.add(d, mathContext));
    }

    public BigComplex obtener(BigInteger fila, BigInteger columna) { return get(fila, columna); }

    public Matriz conElemento(BigInteger fila, BigInteger columna, BigComplex valor) {
        validarIndiceEn(fila, columna, filas, columnas);
        BigComplex v = Objects.requireNonNull(valor, "El valor no puede ser null").round(mathContext);
        BigComplex base = fila.equals(columna) ? diagonalBase : ZERO;
        BigComplex delta = r(v.subtract(base, mathContext));
        Map<BigInteger, Map<BigInteger, BigComplex>> copia = copiarMutable(deltas, mathContext, tolerancia);
        if (esCero(delta)) {
            Map<BigInteger, BigComplex> f = copia.get(fila);
            if (f != null) {
                f.remove(columna);
                if (f.isEmpty()) copia.remove(fila);
            }
        } else {
            copia.computeIfAbsent(fila, k -> new TreeMap<>()).put(columna, delta);
        }
        return new Matriz(filas, columnas, diagonalBase, copia, mathContext, tolerancia);
    }

    public Matriz conElemento(int fila, int columna, BigComplex valor) {
        return conElemento(BigInteger.valueOf(fila), BigInteger.valueOf(columna), valor);
    }

    public Map<Coordenada, BigComplex> entradasExplicitas() {
        Map<Coordenada, BigComplex> salida = new LinkedHashMap<>();
        for (Map.Entry<BigInteger, Map<BigInteger, BigComplex>> fila : deltas.entrySet()) {
            for (Map.Entry<BigInteger, BigComplex> col : fila.getValue().entrySet()) {
                BigComplex total = get(fila.getKey(), col.getKey());
                if (!esCero(total)) salida.put(new Coordenada(fila.getKey(), col.getKey()), total);
            }
        }
        return Collections.unmodifiableMap(salida);
    }

    /** Número exacto de elementos no nulos en precisión arbitraria. */
    public BigInteger contarNoNulosBig() {
        long explicitosNoDiag = 0;
        long diagSobrescritas = 0;
        long diagSobrescritasNoNulas = 0;
        for (Map.Entry<BigInteger, Map<BigInteger, BigComplex>> fila : deltas.entrySet()) {
            BigInteger i = fila.getKey();
            for (Map.Entry<BigInteger, BigComplex> col : fila.getValue().entrySet()) {
                if (i.equals(col.getKey())) {
                    diagSobrescritas++;
                    if (!esCero(r(diagonalBase.add(col.getValue(), mathContext)))) diagSobrescritasNoNulas++;
                } else {
                    explicitosNoDiag++;
                }
            }
        }
        BigInteger total = BigInteger.valueOf(explicitosNoDiag + diagSobrescritasNoNulas);
        if (!esCero(diagonalBase)) {
            total = total.add(filas.subtract(BigInteger.valueOf(diagSobrescritas)));
        }
        return total;
    }

    public BigDecimal densidad() {
        return new BigDecimal(contarNoNulosBig()).divide(new BigDecimal(numeroElementosBig()), mathContext);
    }

    public boolean esNula() { return contarNoNulosBig().signum() == 0; }

    public boolean esDiagonal() {
        for (Map.Entry<BigInteger, Map<BigInteger, BigComplex>> fila : deltas.entrySet()) {
            BigInteger i = fila.getKey();
            for (BigInteger j : fila.getValue().keySet()) {
                if (!i.equals(j)) return false;
            }
        }
        return true;
    }

    public boolean esSimetrica() {
        if (!esCuadrada()) return false;
        for (Map.Entry<BigInteger, Map<BigInteger, BigComplex>> fila : deltas.entrySet()) {
            BigInteger i = fila.getKey();
            for (Map.Entry<BigInteger, BigComplex> col : fila.getValue().entrySet()) {
                BigInteger j = col.getKey();
                if (!i.equals(j) && !Complejos.aproximadamenteIguales(get(i, j), get(j, i), tolerancia, mathContext)) {
                    return false;
                }
            }
        }
        return true;
    }

    public boolean esHermitica() {
        if (!esCuadrada()) return false;
        if (!esCero(BigComplex.valueOf(diagonalBase.im))) return false;
        for (Map.Entry<BigInteger, Map<BigInteger, BigComplex>> fila : deltas.entrySet()) {
            BigInteger i = fila.getKey();
            for (Map.Entry<BigInteger, BigComplex> col : fila.getValue().entrySet()) {
                BigInteger j = col.getKey();
                if (!Complejos.aproximadamenteIguales(get(i, j), get(j, i).conjugate(), tolerancia, mathContext)) {
                    return false;
                }
            }
        }
        return true;
    }

    public Matriz suma(Matriz otra) {
        mismasDimensiones(otra);
        BigComplex db = r(diagonalBase.add(otra.diagonalBase, mathContext));
        Map<BigInteger, Map<BigInteger, BigComplex>> mapa = copiarMutable(deltas, mathContext, tolerancia);
        sumarDeltasEn(mapa, otra.deltas, ONE);
        return new Matriz(filas, columnas, db, mapa, mathContext, tolerancia);
    }

    public Matriz resta(Matriz otra) {
        mismasDimensiones(otra);
        BigComplex db = r(diagonalBase.subtract(otra.diagonalBase, mathContext));
        Map<BigInteger, Map<BigInteger, BigComplex>> mapa = copiarMutable(deltas, mathContext, tolerancia);
        sumarDeltasEn(mapa, otra.deltas, Complejos.MINUS_ONE);
        return new Matriz(filas, columnas, db, mapa, mathContext, tolerancia);
    }

    public Matriz opuesta() { return productoEscalar(Complejos.MINUS_ONE); }

    public Matriz productoEscalar(BigComplex escalar) {
        Objects.requireNonNull(escalar, "El escalar no puede ser null");
        if (esCero(escalar)) return new Matriz(filas, columnas, ZERO, Map.of(), mathContext, tolerancia);
        BigComplex db = r(diagonalBase.multiply(escalar, mathContext));
        Map<BigInteger, Map<BigInteger, BigComplex>> mapa = new TreeMap<>();
        sumarDeltasEn(mapa, deltas, escalar);
        return new Matriz(filas, columnas, db, mapa, mathContext, tolerancia);
    }

    public Matriz productoEscalar(BigDecimal escalar) {
        return productoEscalar(BigComplex.valueOf(Objects.requireNonNull(escalar)));
    }

    public Matriz productoEscalar(BigInteger escalar) {
        return productoEscalar(new BigDecimal(Objects.requireNonNull(escalar)));
    }

    public Matriz productoEscalar(double escalar) {
        if (!Double.isFinite(escalar)) throw new IllegalArgumentException("El escalar debe ser finito");
        return productoEscalar(Complejos.de(escalar));
    }

    public Matriz dividirPorEscalar(BigComplex escalar) {
        Objects.requireNonNull(escalar, "El escalar no puede ser null");
        if (esCero(escalar)) throw new DivisionPorCeroException("No se puede dividir por cero");
        return productoEscalar(escalar.reciprocal(mathContext));
    }

    public Matriz dividirPorEscalar(BigDecimal escalar) {
        return dividirPorEscalar(BigComplex.valueOf(Objects.requireNonNull(escalar)));
    }

    public Matriz dividirPorEscalar(BigInteger escalar) {
        return dividirPorEscalar(new BigDecimal(Objects.requireNonNull(escalar)));
    }

    public Matriz dividirPorEscalar(double escalar) {
        if (!Double.isFinite(escalar)) throw new IllegalArgumentException("El escalar debe ser finito");
        return dividirPorEscalar(Complejos.de(escalar));
    }

    public Matriz traspuesta() {
        Map<BigInteger, Map<BigInteger, BigComplex>> mapa = new TreeMap<>();
        for (Map.Entry<BigInteger, Map<BigInteger, BigComplex>> fila : deltas.entrySet()) {
            for (Map.Entry<BigInteger, BigComplex> col : fila.getValue().entrySet()) {
                mapa.computeIfAbsent(col.getKey(), k -> new TreeMap<>()).put(fila.getKey(), col.getValue());
            }
        }
        return new Matriz(columnas, filas, diagonalBase, mapa, mathContext, tolerancia);
    }

    public Matriz conjugada() {
        Map<BigInteger, Map<BigInteger, BigComplex>> mapa = new TreeMap<>();
        for (Map.Entry<BigInteger, Map<BigInteger, BigComplex>> fila : deltas.entrySet()) {
            Map<BigInteger, BigComplex> f = new TreeMap<>();
            for (Map.Entry<BigInteger, BigComplex> col : fila.getValue().entrySet()) {
                f.put(col.getKey(), col.getValue().conjugate());
            }
            mapa.put(fila.getKey(), f);
        }
        return new Matriz(filas, columnas, diagonalBase.conjugate(), mapa, mathContext, tolerancia);
    }

    public Matriz adjuntaHermitica() { return conjugada().traspuesta(); }

    /** Multiplicación dispersa exacta en O(nnz) válida para cualquier tamaño BigInteger compatible. */
    public Matriz producto(Matriz otra) {
        mismaPolitica(otra);
        if (!columnas.equals(otra.filas)) {
            throw new DimensionMatrizException("Producto disperso incompatible: "
                    + filas + "x" + columnas + " y " + otra.filas + "x" + otra.columnas);
        }
        BigComplex db = (esCuadrada() && otra.esCuadrada())
                ? r(diagonalBase.multiply(otra.diagonalBase, mathContext))
                : ZERO;
        Map<BigInteger, Map<BigInteger, BigComplex>> acc = new TreeMap<>();
        if (!esCero(diagonalBase)) sumarDeltasEn(acc, otra.deltas, diagonalBase);
        if (!esCero(otra.diagonalBase)) sumarDeltasEn(acc, deltas, otra.diagonalBase);
        for (Map.Entry<BigInteger, Map<BigInteger, BigComplex>> filaA : deltas.entrySet()) {
            BigInteger i = filaA.getKey();
            for (Map.Entry<BigInteger, BigComplex> elemA : filaA.getValue().entrySet()) {
                Map<BigInteger, BigComplex> filaB = otra.deltas.get(elemA.getKey());
                if (filaB == null) continue;
                BigComplex aik = elemA.getValue();
                for (Map.Entry<BigInteger, BigComplex> elemB : filaB.entrySet()) {
                    acumular(acc, i, elemB.getKey(), aik.multiply(elemB.getValue(), mathContext));
                }
            }
        }
        return new Matriz(filas, otra.columnas, db, acc, mathContext, tolerancia);
    }

    /** Exponenciación binaria dispersa para exponentes BigInteger no negativos (incluye A^0 = I). */
    public Matriz potencia(BigInteger exponente) {
        exigirCuadrada();
        Objects.requireNonNull(exponente, "El exponente no puede ser null");
        if (exponente.signum() < 0) {
            throw new IllegalArgumentException("La potencia dispersa gigante requiere exponente no negativo");
        }
        Matriz resultado = identidad(filas, mathContext, tolerancia);
        Matriz base = this;
        BigInteger e = exponente;
        while (e.signum() > 0) {
            if (e.testBit(0)) resultado = resultado.producto(base);
            e = e.shiftRight(1);
            if (e.signum() > 0) base = base.producto(base);
        }
        return resultado;
    }

    public Matriz potencia(int exponente) { return potencia(BigInteger.valueOf(exponente)); }

    /** Traza exacta en O(nnz), incluso para matrices 10^50 × 10^50. */
    public BigComplex traza() {
        exigirCuadrada();
        BigComplex suma = esCero(diagonalBase) ? ZERO
                : r(diagonalBase.multiply(new BigDecimal(filas), mathContext));
        for (Map.Entry<BigInteger, Map<BigInteger, BigComplex>> fila : deltas.entrySet()) {
            BigComplex d = fila.getValue().get(fila.getKey());
            if (d != null) suma = r(suma.add(d, mathContext));
        }
        return suma;
    }

    /** Norma de Frobenius exacta en O(nnz) con aritmética BigInteger/BigDecimal. */
    public BigDecimal normaFrobenius() {
        BigDecimal sumaCuadrados = BigDecimal.ZERO;
        long diagSobrescritas = 0;
        for (Map.Entry<BigInteger, Map<BigInteger, BigComplex>> fila : deltas.entrySet()) {
            BigInteger i = fila.getKey();
            for (Map.Entry<BigInteger, BigComplex> col : fila.getValue().entrySet()) {
                BigComplex val;
                if (i.equals(col.getKey())) {
                    diagSobrescritas++;
                    val = r(diagonalBase.add(col.getValue(), mathContext));
                } else {
                    val = col.getValue();
                }
                sumaCuadrados = sumaCuadrados.add(val.absSquare(mathContext), mathContext);
            }
        }
        if (!esCero(diagonalBase)) {
            BigInteger restantes = filas.subtract(BigInteger.valueOf(diagSobrescritas));
            if (restantes.signum() > 0) {
                sumaCuadrados = sumaCuadrados.add(
                        diagonalBase.absSquare(mathContext).multiply(new BigDecimal(restantes), mathContext),
                        mathContext);
            }
        }
        return sumaCuadrados.sqrt(mathContext);
    }

    public BigDecimal normaMaximo() {
        BigDecimal max = BigDecimal.ZERO;
        long diagSobrescritas = 0;
        for (Map.Entry<BigInteger, Map<BigInteger, BigComplex>> fila : deltas.entrySet()) {
            BigInteger i = fila.getKey();
            for (Map.Entry<BigInteger, BigComplex> col : fila.getValue().entrySet()) {
                BigComplex val = i.equals(col.getKey())
                        ? r(diagonalBase.add(col.getValue(), mathContext))
                        : col.getValue();
                if (i.equals(col.getKey())) diagSobrescritas++;
                max = max.max(val.abs(mathContext));
            }
        }
        if (!esCero(diagonalBase) && filas.compareTo(BigInteger.valueOf(diagSobrescritas)) > 0) {
            max = max.max(diagonalBase.abs(mathContext));
        }
        return max;
    }

    /** Submatriz con intervalos [desde, hasta) de precisión arbitraria. */
    public Matriz submatriz(BigInteger filaDesde, BigInteger filaHasta,
                            BigInteger columnaDesde, BigInteger columnaHasta) {
        Objects.requireNonNull(filaDesde); Objects.requireNonNull(filaHasta);
        Objects.requireNonNull(columnaDesde); Objects.requireNonNull(columnaHasta);
        if (filaDesde.signum() < 0 || filaHasta.compareTo(filas) > 0
                || columnaDesde.signum() < 0 || columnaHasta.compareTo(columnas) > 0
                || filaDesde.compareTo(filaHasta) >= 0 || columnaDesde.compareTo(columnaHasta) >= 0) {
            throw new IndiceMatrizException("Intervalo de submatriz BigInteger inválido");
        }
        BigInteger nf = filaHasta.subtract(filaDesde);
        BigInteger nc = columnaHasta.subtract(columnaDesde);
        boolean preservaBase = !esCero(diagonalBase) && nf.equals(nc) && filaDesde.equals(columnaDesde);
        BigComplex nuevaBase = preservaBase ? diagonalBase : ZERO;
        Map<BigInteger, Map<BigInteger, BigComplex>> mapa = new TreeMap<>();
        if (!esCero(diagonalBase) && !preservaBase) {
            BigInteger ini = filaDesde.max(columnaDesde);
            BigInteger fin = filaHasta.min(columnaHasta);
            if (ini.compareTo(fin) < 0) {
                BigInteger cantidad = fin.subtract(ini);
                if (cantidad.compareTo(MAX_INT) > 0) {
                    throw new DimensionMatrizException("La submatriz no alineada intersecta demasiados elementos diagonales");
                }
                for (BigInteger k = ini; k.compareTo(fin) < 0; k = k.add(BigInteger.ONE)) {
                    acumular(mapa, k.subtract(filaDesde), k.subtract(columnaDesde), diagonalBase);
                }
            }
        }
        for (Map.Entry<BigInteger, Map<BigInteger, BigComplex>> fila : deltas.entrySet()) {
            BigInteger i = fila.getKey();
            if (i.compareTo(filaDesde) < 0 || i.compareTo(filaHasta) >= 0) continue;
            BigInteger ni = i.subtract(filaDesde);
            for (Map.Entry<BigInteger, BigComplex> col : fila.getValue().entrySet()) {
                BigInteger j = col.getKey();
                if (j.compareTo(columnaDesde) < 0 || j.compareTo(columnaHasta) >= 0) continue;
                acumular(mapa, ni, j.subtract(columnaDesde), col.getValue());
            }
        }
        return new Matriz(nf, nc, nuevaBase, mapa, mathContext, tolerancia);
    }

    /** Producto de Kronecker disperso con dimensiones resultantes BigInteger exactas. */
    public Matriz productoKronecker(Matriz otra) {
        mismaPolitica(otra);
        BigInteger nf = filas.multiply(otra.filas);
        BigInteger nc = columnas.multiply(otra.columnas);
        if (deltas.isEmpty() && otra.deltas.isEmpty()) {
            BigComplex db = (esCuadrada() && otra.esCuadrada())
                    ? r(diagonalBase.multiply(otra.diagonalBase, mathContext))
                    : ZERO;
            return new Matriz(nf, nc, db, Map.of(), mathContext, tolerancia);
        }
        if (!esCero(diagonalBase) || !esCero(otra.diagonalBase)) {
            throw new OperacionNoDefinidaException(
                    "Kronecker disperso con deltas no vacías exige diagonalBase nula en ambos operandos");
        }
        Map<BigInteger, Map<BigInteger, BigComplex>> mapa = new TreeMap<>();
        for (Map.Entry<BigInteger, Map<BigInteger, BigComplex>> fa : deltas.entrySet()) {
            BigInteger baseI = fa.getKey().multiply(otra.filas);
            for (Map.Entry<BigInteger, BigComplex> ca : fa.getValue().entrySet()) {
                BigInteger baseJ = ca.getKey().multiply(otra.columnas);
                BigComplex aij = ca.getValue();
                for (Map.Entry<BigInteger, Map<BigInteger, BigComplex>> fb : otra.deltas.entrySet()) {
                    BigInteger ni = baseI.add(fb.getKey());
                    for (Map.Entry<BigInteger, BigComplex> cb : fb.getValue().entrySet()) {
                        acumular(mapa, ni, baseJ.add(cb.getKey()), aij.multiply(cb.getValue(), mathContext));
                    }
                }
            }
        }
        return new Matriz(nf, nc, ZERO, mapa, mathContext, tolerancia);
    }

    public Matriz concatenarHorizontal(Matriz otra) {
        mismaPolitica(otra);
        if (!filas.equals(otra.filas)) throw new DimensionMatrizException("Las filas deben coincidir");
        if (!esCero(diagonalBase) || !esCero(otra.diagonalBase)) {
            throw new OperacionNoDefinidaException("Concatenación horizontal dispersa exige diagonalBase nula");
        }
        Map<BigInteger, Map<BigInteger, BigComplex>> mapa = copiarMutable(deltas, mathContext, tolerancia);
        for (Map.Entry<BigInteger, Map<BigInteger, BigComplex>> f : otra.deltas.entrySet()) {
            for (Map.Entry<BigInteger, BigComplex> c : f.getValue().entrySet()) {
                acumular(mapa, f.getKey(), columnas.add(c.getKey()), c.getValue());
            }
        }
        return new Matriz(filas, columnas.add(otra.columnas), ZERO, mapa, mathContext, tolerancia);
    }

    public Matriz concatenarVertical(Matriz otra) {
        mismaPolitica(otra);
        if (!columnas.equals(otra.columnas)) throw new DimensionMatrizException("Las columnas deben coincidir");
        if (!esCero(diagonalBase) || !esCero(otra.diagonalBase)) {
            throw new OperacionNoDefinidaException("Concatenación vertical dispersa exige diagonalBase nula");
        }
        Map<BigInteger, Map<BigInteger, BigComplex>> mapa = copiarMutable(deltas, mathContext, tolerancia);
        for (Map.Entry<BigInteger, Map<BigInteger, BigComplex>> f : otra.deltas.entrySet()) {
            BigInteger ni = filas.add(f.getKey());
            for (Map.Entry<BigInteger, BigComplex> c : f.getValue().entrySet()) {
                acumular(mapa, ni, c.getKey(), c.getValue());
            }
        }
        return new Matriz(filas.add(otra.filas), columnas, ZERO, mapa, mathContext, tolerancia);
    }

    public boolean igualExacta(Matriz otra) {
        if (otra == null || !filas.equals(otra.filas) || !columnas.equals(otra.columnas)) return false;
        return restaSinPoliticaEsNula(otra, BigDecimal.ZERO);
    }

    public boolean aproximadamenteIgual(Matriz otra, BigDecimal tol) {
        Complejos.validarTolerancia(tol);
        if (otra == null || !filas.equals(otra.filas) || !columnas.equals(otra.columnas)) return false;
        return restaSinPoliticaEsNula(otra, tol);
    }

    private boolean restaSinPoliticaEsNula(Matriz otra, BigDecimal tol) {
        long diagComprobadas = 0;
        for (Map.Entry<BigInteger, Map<BigInteger, BigComplex>> f : deltas.entrySet()) {
            BigInteger i = f.getKey();
            for (BigInteger j : f.getValue().keySet()) {
                if (i.equals(j)) diagComprobadas++;
                if (!igualesConTol(get(i, j), otra.get(i, j), tol)) return false;
            }
        }
        for (Map.Entry<BigInteger, Map<BigInteger, BigComplex>> f : otra.deltas.entrySet()) {
            BigInteger i = f.getKey();
            for (BigInteger j : f.getValue().keySet()) {
                Map<BigInteger, BigComplex> propia = deltas.get(i);
                if (propia != null && propia.containsKey(j)) continue;
                if (i.equals(j)) diagComprobadas++;
                if (!igualesConTol(get(i, j), otra.get(i, j), tol)) return false;
            }
        }
        if (esCuadrada() && filas.compareTo(BigInteger.valueOf(diagComprobadas)) > 0) {
            return igualesConTol(diagonalBase, otra.diagonalBase, tol);
        }
        return true;
    }

    private boolean igualesConTol(BigComplex a, BigComplex b, BigDecimal tol) {
        return tol.signum() == 0 ? a.equals(b) : Complejos.aproximadamenteIguales(a, b, tol, mathContext);
    }

    @Override public array.Matriz comoMatrizArray() {
        return new array.Matriz(aDatosDensos(), mathContext, tolerancia);
    }

    @Override public lista.Matriz comoMatrizLista() {
        return new lista.Matriz(aDatosDensos(), mathContext, tolerancia);
    }

    private BigComplex[][] aDatosDensos() {
        int f = filas();
        int c = columnas();
        BigComplex[][] d = new BigComplex[f][c];
        for (int i = 0; i < f; i++) {
            for (int j = 0; j < c; j++) {
                d[i][j] = i == j ? diagonalBase : ZERO;
            }
        }
        for (Map.Entry<BigInteger, Map<BigInteger, BigComplex>> fila : deltas.entrySet()) {
            int i = fila.getKey().intValueExact();
            for (Map.Entry<BigInteger, BigComplex> col : fila.getValue().entrySet()) {
                int j = col.getKey().intValueExact();
                d[i][j] = r(d[i][j].add(col.getValue(), mathContext));
            }
        }
        return d;
    }

    private void sumarDeltasEn(Map<BigInteger, Map<BigInteger, BigComplex>> destino,
                               Map<BigInteger, Map<BigInteger, BigComplex>> origen, BigComplex factor) {
        for (Map.Entry<BigInteger, Map<BigInteger, BigComplex>> fila : origen.entrySet()) {
            BigInteger i = fila.getKey();
            for (Map.Entry<BigInteger, BigComplex> col : fila.getValue().entrySet()) {
                acumular(destino, i, col.getKey(), col.getValue().multiply(factor, mathContext));
            }
        }
    }

    private void acumular(Map<BigInteger, Map<BigInteger, BigComplex>> destino,
                          BigInteger fila, BigInteger col, BigComplex incremento) {
        BigComplex inc = r(incremento);
        if (esCero(inc)) return;
        Map<BigInteger, BigComplex> f = destino.computeIfAbsent(fila, k -> new TreeMap<>());
        BigComplex prev = f.get(col);
        BigComplex nuevo = prev == null ? inc : r(prev.add(inc, mathContext));
        if (esCero(nuevo)) {
            f.remove(col);
            if (f.isEmpty()) destino.remove(fila);
        } else {
            f.put(col, nuevo);
        }
    }

    private void exigirCuadrada() {
        if (!esCuadrada()) {
            throw new MatrizNoCuadradaException("La operación requiere matriz cuadrada, no " + filas + "x" + columnas);
        }
    }

    private void mismaPolitica(Matriz otra) {
        Objects.requireNonNull(otra, "La matriz dispersa no puede ser null");
        if (!mathContext.equals(otra.mathContext) || tolerancia.compareTo(otra.tolerancia) != 0) {
            throw new OperacionNoDefinidaException("No se mezclan políticas de precisión distintas");
        }
    }

    private void mismasDimensiones(Matriz otra) {
        mismaPolitica(otra);
        if (!filas.equals(otra.filas) || !columnas.equals(otra.columnas)) {
            throw new DimensionMatrizException("Dimensiones incompatibles: "
                    + filas + "x" + columnas + " y " + otra.filas + "x" + otra.columnas);
        }
    }

    private BigComplex r(BigComplex valor) { return valor.round(mathContext); }
    private boolean esCero(BigComplex valor) { return Complejos.esCero(valor, tolerancia, mathContext); }

    private static MathContext validarContexto(MathContext mc) {
        Objects.requireNonNull(mc, "El MathContext no puede ser null");
        if (mc.getPrecision() == 0) {
            throw new IllegalArgumentException("No se admite MathContext.UNLIMITED; especifique una precisión finita");
        }
        return mc;
    }

    private static int exactInt(BigInteger valor, String nombre) {
        if (valor.compareTo(MAX_INT) > 0) {
            throw new DimensionMatrizException("La dimensión " + nombre + "=" + valor
                    + " excede Integer.MAX_VALUE y no puede convertirse a representación densa");
        }
        return valor.intValueExact();
    }

    private static void validarIndiceEn(BigInteger fila, BigInteger columna, BigInteger filas, BigInteger columnas) {
        Objects.requireNonNull(fila, "El índice de fila no puede ser null");
        Objects.requireNonNull(columna, "El índice de columna no puede ser null");
        if (fila.signum() < 0 || fila.compareTo(filas) >= 0 || columna.signum() < 0 || columna.compareTo(columnas) >= 0) {
            throw new IndiceMatrizException("Índice (" + fila + "," + columna + ") fuera de " + filas + "x" + columnas);
        }
    }

    private static Map<BigInteger, Map<BigInteger, BigComplex>> copiarMutable(
            Map<BigInteger, Map<BigInteger, BigComplex>> origen, MathContext mc, BigDecimal tol) {
        Map<BigInteger, Map<BigInteger, BigComplex>> copia = new TreeMap<>();
        for (Map.Entry<BigInteger, Map<BigInteger, BigComplex>> f : origen.entrySet()) {
            Map<BigInteger, BigComplex> fila = new TreeMap<>();
            for (Map.Entry<BigInteger, BigComplex> c : f.getValue().entrySet()) {
                BigComplex z = c.getValue().round(mc);
                if (!Complejos.esCero(z, tol, mc)) fila.put(c.getKey(), z);
            }
            if (!fila.isEmpty()) copia.put(f.getKey(), fila);
        }
        return copia;
    }

    private static Map<BigInteger, Map<BigInteger, BigComplex>> congelar(
            Map<BigInteger, Map<BigInteger, BigComplex>> origen) {
        if (origen.isEmpty()) return Map.of();
        Map<BigInteger, Map<BigInteger, BigComplex>> res = new TreeMap<>();
        for (Map.Entry<BigInteger, Map<BigInteger, BigComplex>> f : origen.entrySet()) {
            if (!f.getValue().isEmpty()) {
                res.put(f.getKey(), Collections.unmodifiableMap(new TreeMap<>(f.getValue())));
            }
        }
        return Collections.unmodifiableMap(res);
    }

    @Override public boolean equals(Object o) {
        return o instanceof Matriz m && igualExacta(m);
    }

    @Override public int hashCode() {
        return Objects.hash(filas, columnas, diagonalBase, deltas);
    }

    @Override public String toString() {
        return "MatrizDispersa[" + filas + "x" + columnas + ", diagonalBase=" + diagonalBase
                + ", deltas=" + deltas.values().stream().mapToInt(Map::size).sum() + "]";
    }
}
