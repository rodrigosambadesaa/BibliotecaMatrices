import ch.obermuhlner.math.big.BigComplex;
import comun.AlgoritmoMultiplicacion;
import comun.Complejos;
import comun.excepciones.DimensionMatrizException;
import comun.excepciones.MatrizNoCuadradaException;
import comun.excepciones.OperacionNoDefinidaException;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;
import org.junit.jupiter.params.provider.ValueSource;

import java.math.BigDecimal;
import java.math.MathContext;
import java.util.EnumSet;
import java.util.Random;
import java.util.Set;

import static org.junit.jupiter.api.Assertions.*;

class MultiplicacionAlgoritmosTest {
    private static final BigDecimal TOL = new BigDecimal("1E-20");
    private static final Set<AlgoritmoMultiplicacion> ALGORITMOS_GENERALES = EnumSet.complementOf(
            EnumSet.of(AlgoritmoMultiplicacion.STRASSEN_POTENCIA_DE_2));

    private static BigComplex[][] complejosDeterministas(int filas, int columnas, long semilla) {
        Random random = new Random(semilla);
        BigComplex[][] datos = new BigComplex[filas][columnas];
        for (int i = 0; i < filas; i++) {
            for (int j = 0; j < columnas; j++) {
                BigDecimal re = BigDecimal.valueOf(random.nextInt(19) - 9).divide(BigDecimal.valueOf(2));
                BigDecimal im = BigDecimal.valueOf(random.nextInt(19) - 9).divide(BigDecimal.valueOf(2));
                datos[i][j] = BigComplex.valueOf(re, im);
            }
        }
        return datos;
    }

    @ParameterizedTest
    @ValueSource(ints = {1, 2, 4, 8, 16})
    void todosLosAlgoritmosCoincidenEnCuadradasPotenciaDe2(int orden) {
        array.Matriz a = new array.Matriz(complejosDeterministas(orden, orden, 100L + orden));
        array.Matriz b = new array.Matriz(complejosDeterministas(orden, orden, 200L + orden));
        array.Matriz esperado = a.producto(b);

        for (AlgoritmoMultiplicacion algoritmo : AlgoritmoMultiplicacion.values()) {
            array.Matriz obtenido = a.producto(b, algoritmo);
            assertTrue(esperado.aproximadamenteIgual(obtenido, TOL),
                    "Discrepancia en orden " + orden + " con " + algoritmo);
        }

        for (int umbral : new int[]{1, 2, 4, 8}) {
            assertTrue(esperado.aproximadamenteIgual(a.productoStrassenPotenciaDe2(b, umbral), TOL));
            assertTrue(esperado.aproximadamenteIgual(a.productoStrassen(b, umbral), TOL));
            assertTrue(esperado.aproximadamenteIgual(a.productoStrassenConRelleno(b, umbral), TOL));
            assertTrue(esperado.aproximadamenteIgual(a.productoStrassenWinograd(b, umbral), TOL));
            assertTrue(esperado.aproximadamenteIgual(a.productoDivideYVenceras(b, umbral), TOL));
            assertTrue(esperado.aproximadamenteIgual(a.productoBloques(b, umbral), TOL));
        }
    }

    @ParameterizedTest
    @ValueSource(ints = {3, 5, 6, 7, 9, 10, 13, 15, 17})
    void algoritmosGeneralesCoincidenEnCuadradasNoPotenciaDe2(int orden) {
        array.Matriz a = new array.Matriz(complejosDeterministas(orden, orden, 300L + orden));
        array.Matriz b = new array.Matriz(complejosDeterministas(orden, orden, 400L + orden));
        array.Matriz esperado = a.producto(b);

        for (AlgoritmoMultiplicacion algoritmo : ALGORITMOS_GENERALES) {
            assertTrue(esperado.aproximadamenteIgual(a.producto(b, algoritmo), TOL),
                    "Discrepancia en cuadrada " + orden + "x" + orden + " con " + algoritmo);
        }

        for (int umbral : new int[]{1, 2, 3, 5}) {
            assertTrue(esperado.aproximadamenteIgual(a.productoStrassen(b, umbral), TOL));
            assertTrue(esperado.aproximadamenteIgual(a.productoStrassenConRelleno(b, umbral), TOL));
            assertTrue(esperado.aproximadamenteIgual(a.productoStrassenWinograd(b, umbral), TOL));
            assertTrue(esperado.aproximadamenteIgual(a.productoDivideYVenceras(b, umbral), TOL));
        }
    }

    @ParameterizedTest
    @CsvSource({
            "1, 1, 1",
            "1, 5, 1",
            "5, 1, 4",
            "2, 3, 5",
            "3, 2, 5",
            "3, 5, 2",
            "3, 5, 7",
            "4, 6, 8",
            "7, 3, 11",
            "9, 13, 5",
            "11, 7, 13",
            "6, 11, 4"
    })
    void algoritmosGeneralesCoincidenEnRectangularesDeTodasLasParidades(int m, int k, int n) {
        array.Matriz a = new array.Matriz(complejosDeterministas(m, k, 1000L + m * 31L + k));
        array.Matriz b = new array.Matriz(complejosDeterministas(k, n, 2000L + k * 31L + n));
        array.Matriz esperado = a.producto(b);

        for (AlgoritmoMultiplicacion algoritmo : ALGORITMOS_GENERALES) {
            array.Matriz resultado = a.producto(b, algoritmo);
            assertEquals(m, resultado.filas());
            assertEquals(n, resultado.columnas());
            assertTrue(esperado.aproximadamenteIgual(resultado, TOL),
                    "Discrepancia en " + m + "x" + k + " · " + k + "x" + n + " con " + algoritmo);
        }

        for (int tamanoBloque : new int[]{1, 2, 3, 7, 50}) {
            assertTrue(esperado.aproximadamenteIgual(a.productoBloques(b, tamanoBloque), TOL));
        }
        for (int umbral : new int[]{1, 2, 3, 6}) {
            assertTrue(esperado.aproximadamenteIgual(a.productoStrassen(b, umbral), TOL));
            assertTrue(esperado.aproximadamenteIgual(a.productoStrassenConRelleno(b, umbral), TOL));
            assertTrue(esperado.aproximadamenteIgual(a.productoStrassenWinograd(b, umbral), TOL));
            assertTrue(esperado.aproximadamenteIgual(a.productoDivideYVenceras(b, umbral), TOL));
        }
    }

    @Test
    void conservaRepresentacionEInmutabilidadEntreArrayYLista() {
        array.Matriz aArr = new array.Matriz(complejosDeterministas(4, 4, 55));
        lista.Matriz bLst = new lista.Matriz(complejosDeterministas(4, 4, 66));
        lista.Matriz aLst = aArr.comoMatrizLista();
        array.Matriz bArr = bLst.comoMatrizArray();
        array.Matriz copiaA = new array.Matriz(aArr);
        lista.Matriz copiaB = new lista.Matriz(bLst);

        array.Matriz esperado = aArr.producto(bArr);
        for (AlgoritmoMultiplicacion algoritmo : AlgoritmoMultiplicacion.values()) {
            array.Matriz resArr = aArr.producto(bLst, algoritmo);
            lista.Matriz resLst = aLst.producto(bArr, algoritmo);
            lista.Matriz resLstLst = aLst.producto(bLst, algoritmo);

            assertInstanceOf(array.Matriz.class, resArr);
            assertInstanceOf(lista.Matriz.class, resLst);
            assertInstanceOf(lista.Matriz.class, resLstLst);
            assertTrue(esperado.aproximadamenteIgual(resArr, TOL));
            assertTrue(esperado.aproximadamenteIgual(resLst, TOL));
            assertTrue(esperado.aproximadamenteIgual(resLstLst, TOL));
        }

        array.Matriz rectArr = new array.Matriz(complejosDeterministas(5, 7, 77));
        lista.Matriz rectLst = new lista.Matriz(complejosDeterministas(7, 3, 88));
        array.Matriz esperadoRect = rectArr.producto(rectLst);
        for (AlgoritmoMultiplicacion algoritmo : ALGORITMOS_GENERALES) {
            lista.Matriz res = rectArr.comoMatrizLista().producto(rectLst, algoritmo);
            assertInstanceOf(lista.Matriz.class, res);
            assertTrue(esperadoRect.aproximadamenteIgual(res, TOL));
        }

        assertEquals(copiaA, aArr);
        assertEquals(copiaB, bLst);
    }

    @Test
    void propiedadesAlgebraicasYNoConmutatividad() {
        array.Matriz a = new array.Matriz(complejosDeterministas(5, 5, 701));
        array.Matriz b = new array.Matriz(complejosDeterministas(5, 5, 702));
        array.Matriz c = new array.Matriz(complejosDeterministas(5, 5, 703));
        array.Matriz id = array.Matriz.identidad(5);
        array.Matriz cero = array.Matriz.cero(5, 5);

        assertFalse(a.producto(b).aproximadamenteIgual(b.producto(a), TOL),
                "Las matrices de prueba deben ser no conmutativas");

        for (AlgoritmoMultiplicacion algoritmo : ALGORITMOS_GENERALES) {
            assertTrue(a.aproximadamenteIgual(a.producto(id, algoritmo), TOL));
            assertTrue(a.aproximadamenteIgual(id.producto(a, algoritmo), TOL));
            assertTrue(a.producto(cero, algoritmo).esNula());

            array.Matriz izqAsoc = a.producto(b, algoritmo).producto(c, algoritmo);
            array.Matriz derAsoc = a.producto(b.producto(c, algoritmo), algoritmo);
            assertTrue(izqAsoc.aproximadamenteIgual(derAsoc, TOL), "Asociatividad en " + algoritmo);

            array.Matriz izqDist = a.producto(b.suma(c), algoritmo);
            array.Matriz derDist = a.producto(b, algoritmo).suma(a.producto(c, algoritmo));
            assertTrue(izqDist.aproximadamenteIgual(derDist, TOL), "Distributividad en " + algoritmo);

            array.Matriz adjProducto = a.producto(b, algoritmo).adjuntaHermitica();
            array.Matriz prodAdj = b.adjuntaHermitica().producto(a.adjuntaHermitica(), algoritmo);
            assertTrue(adjProducto.aproximadamenteIgual(prodAdj, TOL), "Adjunta del producto en " + algoritmo);
        }
    }

    @Test
    void respetaPoliticaDePrecisionYRechazaMezclas() {
        MathContext mc64 = MathContext.DECIMAL64;
        BigDecimal tol64 = new BigDecimal("1E-10");
        array.Matriz a64 = new array.Matriz(complejosDeterministas(4, 4, 901), mc64, tol64);
        array.Matriz b64 = new array.Matriz(complejosDeterministas(4, 4, 902), mc64, tol64);
        array.Matriz otraPolitica = new array.Matriz(complejosDeterministas(4, 4, 903));

        array.Matriz esperado = a64.producto(b64);
        for (AlgoritmoMultiplicacion algoritmo : AlgoritmoMultiplicacion.values()) {
            array.Matriz res = a64.producto(b64, algoritmo);
            assertEquals(mc64, res.mathContext());
            assertEquals(0, tol64.compareTo(res.tolerancia()));
            assertTrue(esperado.aproximadamenteIgual(res, tol64));
            assertThrows(OperacionNoDefinidaException.class, () -> a64.producto(otraPolitica, algoritmo));
        }
    }

    @Test
    void validacionesYExcepcionesDeStrassenPotenciaDe2YParametros() {
        array.Matriz m3x3 = array.Matriz.identidad(3);
        array.Matriz m5x5 = array.Matriz.identidad(5);
        array.Matriz m6x6 = array.Matriz.identidad(6);
        array.Matriz m2x2 = array.Matriz.identidad(2);
        array.Matriz m4x4 = array.Matriz.identidad(4);
        array.Matriz m2x4 = new array.Matriz(2, 4, Complejos.ONE);
        array.Matriz m4x2 = new array.Matriz(4, 2, Complejos.ONE);

        // Strassen potencia de 2 rechaza órdenes no potencia de 2
        assertThrows(DimensionMatrizException.class, () -> m3x3.productoStrassenPotenciaDe2(m3x3));
        assertThrows(DimensionMatrizException.class, () -> m5x5.productoStrassenPotenciaDe2(m5x5));
        assertThrows(DimensionMatrizException.class, () -> m6x6.productoStrassenPotenciaDe2(m6x6));
        assertThrows(DimensionMatrizException.class, () -> m3x3.producto(m3x3, AlgoritmoMultiplicacion.STRASSEN_POTENCIA_DE_2));

        // Strassen potencia de 2 rechaza matrices rectangulares o de distinto orden
        assertThrows(MatrizNoCuadradaException.class, () -> m2x4.productoStrassenPotenciaDe2(m4x4));
        assertThrows(MatrizNoCuadradaException.class, () -> m4x4.productoStrassenPotenciaDe2(m4x2));
        assertThrows(DimensionMatrizException.class, () -> m2x2.productoStrassenPotenciaDe2(m4x4));

        // Dimensiones incompatibles en todos los algoritmos
        for (AlgoritmoMultiplicacion algoritmo : AlgoritmoMultiplicacion.values()) {
            assertThrows(DimensionMatrizException.class, () -> m2x2.producto(m3x3, algoritmo));
            assertThrows(NullPointerException.class, () -> m2x2.producto(null, algoritmo));
        }
        assertThrows(NullPointerException.class, () -> m2x2.producto(m2x2, null));

        // Umbrales y tamaños de bloque no positivos
        for (int invalido : new int[]{0, -1, -5}) {
            assertThrows(IllegalArgumentException.class, () -> m2x2.productoBloques(m2x2, invalido));
            assertThrows(IllegalArgumentException.class, () -> m2x2.productoDivideYVenceras(m2x2, invalido));
            assertThrows(IllegalArgumentException.class, () -> m2x2.productoStrassenPotenciaDe2(m2x2, invalido));
            assertThrows(IllegalArgumentException.class, () -> m2x2.productoStrassen(m2x2, invalido));
            assertThrows(IllegalArgumentException.class, () -> m2x2.productoStrassenConRelleno(m2x2, invalido));
            assertThrows(IllegalArgumentException.class, () -> m2x2.productoStrassenWinograd(m2x2, invalido));
        }
    }
}
