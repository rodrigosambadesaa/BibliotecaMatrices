import ch.obermuhlner.math.big.BigComplex;
import comun.AbstractMatriz;
import comun.AbstractMatriz3D;
import comun.Complejos;
import comun.excepciones.DimensionMatrizException;
import comun.excepciones.DivisionPorCeroException;
import comun.excepciones.IndiceMatrizException;
import comun.excepciones.MatrizNoCuadradaException;
import comun.excepciones.OperacionNoDefinidaException;
import org.junit.jupiter.api.Test;
import otros.MatrizBooleana;
import otros.MatrizModular;

import java.lang.reflect.Field;
import java.math.BigDecimal;
import java.math.BigInteger;
import java.math.MathContext;
import java.util.Map;

import static org.junit.jupiter.api.Assertions.*;

class DimensionesBigIntegerTest {
    private static final BigDecimal TOL = new BigDecimal("1E-18");

    @Test void camposDeDimensionSonRealmenteBigIntegerEnTodaLaBiblioteca() throws Exception {
        Field f2d = AbstractMatriz.class.getDeclaredField("filas");
        Field c2d = AbstractMatriz.class.getDeclaredField("columnas");
        assertEquals(BigInteger.class, f2d.getType());
        assertEquals(BigInteger.class, c2d.getType());

        Field k3d = AbstractMatriz3D.class.getDeclaredField("capas");
        Field f3d = AbstractMatriz3D.class.getDeclaredField("filas");
        Field c3d = AbstractMatriz3D.class.getDeclaredField("columnas");
        assertEquals(BigInteger.class, k3d.getType());
        assertEquals(BigInteger.class, f3d.getType());
        assertEquals(BigInteger.class, c3d.getType());

        assertEquals(BigInteger.class, MatrizBooleana.class.getDeclaredField("filas").getType());
        assertEquals(BigInteger.class, MatrizBooleana.class.getDeclaredField("columnas").getType());
        assertEquals(BigInteger.class, MatrizModular.class.getDeclaredField("filas").getType());
        assertEquals(BigInteger.class, MatrizModular.class.getDeclaredField("columnas").getType());
        assertEquals(BigInteger.class, dispersa.Matriz.class.getDeclaredField("filas").getType());
        assertEquals(BigInteger.class, dispersa.Matriz.class.getDeclaredField("columnas").getType());
    }

    @Test void apiBigIntegerEnImplementacionesDensasYOtrosCuerpos() {
        array.Matriz a = new array.Matriz(BigInteger.TWO, BigInteger.valueOf(3))
                .conElemento(BigInteger.ONE, BigInteger.TWO, Complejos.de(7));
        assertEquals(BigInteger.TWO, a.filasBig());
        assertEquals(BigInteger.valueOf(3), a.columnasBig());
        assertEquals(BigInteger.valueOf(6), a.numeroElementosBig());
        assertEquals(Complejos.de(7), a.get(BigInteger.ONE, BigInteger.TWO));
        assertEquals(Complejos.de(7), a.obtener(BigInteger.ONE, BigInteger.TWO));
        assertEquals(Complejos.de(7), a.submatriz(BigInteger.ONE, BigInteger.TWO,
                BigInteger.TWO, BigInteger.valueOf(3)).get(0, 0));
        assertEquals(BigInteger.valueOf(3), a.reshape(BigInteger.valueOf(3), BigInteger.TWO).filasBig());
        assertEquals(BigInteger.valueOf(4), a.redimensionar(BigInteger.valueOf(4), BigInteger.TWO, BigComplex.ZERO).filasBig());
        assertEquals(a, a.vectorizarPorFilas().desvectorizar(BigInteger.TWO, BigInteger.valueOf(3), false));

        lista.Matriz l = lista.Matriz.identidad(BigInteger.valueOf(3));
        assertEquals(BigInteger.valueOf(3), l.getFilasBig());
        assertEquals(BigInteger.valueOf(9), l.numeroElementosBig());
        assertEquals(BigComplex.ONE, l.get(BigInteger.TWO, BigInteger.TWO));

        // 3D con BigInteger
        array.Matriz3D t = array.Matriz3D.identidad(BigInteger.TWO);
        assertEquals(BigInteger.TWO, t.capasBig());
        assertEquals(BigInteger.valueOf(8), t.numeroElementosBig());
        assertEquals(BigComplex.ONE, t.get(BigInteger.ONE, BigInteger.ONE, BigInteger.ONE));
        assertEquals(BigInteger.TWO, new lista.Matriz3D(BigInteger.TWO, BigInteger.TWO, BigInteger.TWO).filasBig());

        // Booleana y Modular con BigInteger
        MatrizBooleana b = MatrizBooleana.identidad(BigInteger.valueOf(3));
        assertEquals(BigInteger.valueOf(3), b.filasBig());
        assertEquals(BigInteger.valueOf(9), b.numeroElementosBig());
        assertTrue(b.get(BigInteger.TWO, BigInteger.TWO));

        MatrizModular m = MatrizModular.identidad(BigInteger.valueOf(3), 7);
        assertEquals(BigInteger.valueOf(3), m.columnasBig());
        assertEquals(BigInteger.valueOf(9), m.numeroElementosBig());
        assertEquals(1, m.get(BigInteger.ONE, BigInteger.ONE));

        // Dimensiones > Integer.MAX_VALUE rechazadas limpiamente en almacenamiento denso
        BigInteger gigante = BigInteger.TEN.pow(20);
        assertThrows(DimensionMatrizException.class, () -> array.Matriz.cero(gigante, BigInteger.TWO));
        assertThrows(DimensionMatrizException.class, () -> lista.Matriz.identidad(gigante));
        assertThrows(DimensionMatrizException.class, () -> array.Matriz3D.cero(gigante, BigInteger.ONE, BigInteger.ONE));
        assertThrows(DimensionMatrizException.class, () -> MatrizBooleana.cero(gigante, BigInteger.ONE));
        assertThrows(DimensionMatrizException.class, () -> MatrizModular.identidad(gigante, 5));
    }

    @Test void matricesGigantesDispersasConDimensionesSuperioresAIntYLong() {
        BigInteger n = BigInteger.TEN.pow(50);
        BigInteger m = BigInteger.TEN.pow(40);
        BigInteger k = BigInteger.TEN.pow(35);
        BigInteger i0 = BigInteger.TEN.pow(25);
        BigInteger j0 = BigInteger.TEN.pow(28);

        // Identidad 10^50 x 10^50 en O(1) memoria
        dispersa.Matriz id = dispersa.Matriz.identidad(n);
        assertEquals(n, id.filasBig());
        assertEquals(n, id.columnasBig());
        assertEquals(BigInteger.TEN.pow(100), id.numeroElementosBig());
        assertEquals(n, id.contarNoNulosBig());
        assertEquals(BigComplex.ONE, id.get(i0, i0));
        assertEquals(BigComplex.ZERO, id.get(i0, j0));
        assertTrue(id.esCuadrada());
        assertTrue(id.esDiagonal());
        assertTrue(id.esSimetrica());
        assertTrue(id.esHermitica());
        assertEquals(0, id.traza().re.compareTo(new BigDecimal(n)));
        assertTrue(id.normaFrobenius().subtract(new BigDecimal(BigInteger.TEN.pow(25))).abs().compareTo(TOL) <= 0);
        assertEquals(0, id.normaMaximo().compareTo(BigDecimal.ONE));

        // Escalar 10^50 x 10^50 y aritmética dispersa
        dispersa.Matriz esc = dispersa.Matriz.escalar(n, BigComplex.valueOf(3, 4));
        assertEquals(BigComplex.valueOf(3, 4), esc.get(j0, j0));
        assertEquals(BigComplex.valueOf(3, -4), esc.adjuntaHermitica().get(j0, j0));
        assertTrue(esc.aproximadamenteIgual(esc.productoEscalar(BigInteger.TEN.pow(15)).dividirPorEscalar(BigInteger.TEN.pow(15)), TOL));

        // Multiplicación rectangular gigante: (10^40 x 10^35) · (10^35 x 10^50)
        BigInteger p0 = BigInteger.TEN.pow(20);
        dispersa.Matriz rectA = dispersa.Matriz.cero(m, k)
                .conElemento(i0, p0, BigComplex.valueOf(2, 1))
                .conElemento(i0, p0.add(BigInteger.ONE), BigComplex.valueOf(0, -3));
        dispersa.Matriz rectB = dispersa.Matriz.cero(k, n)
                .conElemento(p0, j0, BigComplex.valueOf(4, -2))
                .conElemento(p0.add(BigInteger.ONE), j0, BigComplex.valueOf(1, 5));
        dispersa.Matriz prod = rectA.producto(rectB);
        assertEquals(m, prod.filasBig());
        assertEquals(n, prod.columnasBig());
        // (2+i)(4-2i) + (-3i)(1+5i) = (10 + 0i) + (15 - 3i) = 25 - 3i
        assertTrue(Complejos.aproximadamenteIguales(BigComplex.valueOf(25, -3),
                prod.get(i0, j0), TOL, prod.mathContext()));
        assertEquals(BigInteger.ONE, prod.contarNoNulosBig());

        // Potencia BigInteger de matriz 10^50 x 10^50: (I + E_{i0, i0+1})^(10^20)
        BigInteger i1 = i0.add(BigInteger.ONE);
        BigInteger exp = BigInteger.TEN.pow(20);
        dispersa.Matriz unipotente = id.conElemento(i0, i1, BigComplex.ONE);
        dispersa.Matriz pot = unipotente.potencia(exp);
        assertTrue(Complejos.aproximadamenteIguales(BigComplex.valueOf(new BigDecimal(exp)),
                pot.get(i0, i1), new BigDecimal("1E-10"), pot.mathContext()));
        assertEquals(BigComplex.ONE, pot.get(i0, i0));
        assertEquals(id, unipotente.potencia(BigInteger.ZERO));

        // Producto de Kronecker: I_{10^20} ⊗ I_{10^20} = I_{10^40}
        BigInteger n20 = BigInteger.TEN.pow(20);
        dispersa.Matriz kronId = dispersa.Matriz.identidad(n20).productoKronecker(dispersa.Matriz.identidad(n20));
        assertEquals(BigInteger.TEN.pow(40), kronId.filasBig());
        assertEquals(BigComplex.ONE, kronId.get(i0, i0));

        // Kronecker disperso con deltas
        dispersa.Matriz k1 = dispersa.Matriz.desdeEntradas(n20, n20,
                Map.of(new dispersa.Matriz.Coordenada(BigInteger.TWO, BigInteger.ONE), Complejos.de(3)));
        dispersa.Matriz k2 = dispersa.Matriz.desdeEntradas(n20, n20,
                Map.of(new dispersa.Matriz.Coordenada(BigInteger.ONE, BigInteger.TWO), Complejos.de(5)));
        dispersa.Matriz kron = k1.productoKronecker(k2);
        assertEquals(BigInteger.TEN.pow(40), kron.filasBig());
        assertEquals(Complejos.de(15), kron.get(n20.multiply(BigInteger.TWO).add(BigInteger.ONE),
                n20.add(BigInteger.TWO)));
    }

    @Test void interoperabilidadBloquesSubmatrizYValidacionesDispersa() {
        BigInteger n = BigInteger.TEN.pow(30);
        BigInteger off = BigInteger.TEN.pow(22);
        array.Matriz bloque = new array.Matriz(new double[][]{{1, 2}, {3, 4}});

        // Embeber bloque 2x2 en coordenadas 10^22 y extraerlo de vuelta como array.Matriz / lista.Matriz
        dispersa.Matriz gigante = dispersa.Matriz.desdeBloqueEn(n, n, off, off, bloque);
        dispersa.Matriz corte = gigante.submatriz(off, off.add(BigInteger.TWO), off, off.add(BigInteger.TWO));
        assertEquals(bloque, corte.comoMatrizArray());
        assertEquals(bloque.comoMatrizLista(), corte.comoMatrizLista());
        assertEquals(bloque, bloque.comoMatrizDispersa().comoMatrizArray());

        // Concatenación horizontal y vertical a escala BigInteger
        dispersa.Matriz h = gigante.concatenarHorizontal(gigante);
        assertEquals(n.multiply(BigInteger.TWO), h.columnasBig());
        assertEquals(Complejos.de(4), h.get(off.add(BigInteger.ONE), n.add(off).add(BigInteger.ONE)));
        dispersa.Matriz v = gigante.concatenarVertical(gigante);
        assertEquals(n.multiply(BigInteger.TWO), v.filasBig());

        // Validaciones de dominio y límites
        assertThrows(DimensionMatrizException.class, gigante::filas);
        assertThrows(DimensionMatrizException.class, gigante::comoMatrizArray);
        assertThrows(DimensionMatrizException.class, gigante::comoMatrizLista);
        assertThrows(IndiceMatrizException.class, () -> gigante.get(n, BigInteger.ZERO));
        assertThrows(IndiceMatrizException.class, () -> gigante.get(BigInteger.valueOf(-1), BigInteger.ZERO));
        assertThrows(DivisionPorCeroException.class, () -> gigante.dividirPorEscalar(BigComplex.ZERO));
        assertThrows(MatrizNoCuadradaException.class, () -> dispersa.Matriz.cero(n, BigInteger.TWO).traza());
        assertThrows(IllegalArgumentException.class, () -> gigante.potencia(BigInteger.valueOf(-1)));
        assertThrows(OperacionNoDefinidaException.class, () -> gigante.suma(
                dispersa.Matriz.cero(n, n, MathContext.DECIMAL64, new BigDecimal("1E-10"))));
    }
}
