import ch.obermuhlner.math.big.BigComplex;
import comun.AlgoritmoMultiplicacion;
import comun.Complejos;
import comun.excepciones.DimensionMatrizException;
import comun.excepciones.DivisionPorCeroException;
import comun.excepciones.IndiceMatrizException;
import comun.excepciones.MatrizNoCuadradaException;
import comun.excepciones.MatrizNoHermiticaException;
import comun.excepciones.MatrizSingularException;
import comun.excepciones.NoDefinidaPositivaException;
import comun.excepciones.OperacionNoDefinidaException;
import comun.resultados.ResultadoDiagonalizacion;
import comun.resultados.ResultadoIterativo;
import comun.resultados.ResultadoLU;
import comun.resultados.ResultadoQR;
import comun.resultados.ResultadoSVD;
import org.junit.jupiter.api.Test;
import otros.MatrizBooleana;
import otros.MatrizModular;

import java.math.BigDecimal;
import java.math.BigInteger;
import java.math.MathContext;
import java.util.List;

import static org.junit.jupiter.api.Assertions.*;

class AlgoritmosYRestriccionesTest {
    private static final BigDecimal TOL = new BigDecimal("1E-18");

    @Test void multiplicacion3MCompleja() {
        array.Matriz a = new array.Matriz(new BigComplex[][]{
                {BigComplex.valueOf(1, 2), BigComplex.valueOf(-3, 1), BigComplex.valueOf(0, 4)},
                {BigComplex.valueOf(2, -1), BigComplex.valueOf(5, 0), BigComplex.valueOf(1, -2)}
        });
        lista.Matriz b = new lista.Matriz(new BigComplex[][]{
                {BigComplex.valueOf(2, 1), BigComplex.valueOf(0, -3)},
                {BigComplex.valueOf(-1, 2), BigComplex.valueOf(4, 1)},
                {BigComplex.valueOf(3, -1), BigComplex.valueOf(2, 2)}
        });
        array.Matriz esperado = a.producto(b);
        assertTrue(esperado.aproximadamenteIgual(a.producto3M(b), TOL));
        assertTrue(esperado.aproximadamenteIgual(a.producto(b, AlgoritmoMultiplicacion.TRES_M), TOL));
        assertInstanceOf(lista.Matriz.class, a.comoMatrizLista().producto3M(b));
    }

    @Test void pivoteoTotalYEscalado() {
        array.Matriz a = new array.Matriz(new double[][]{
                {1e-10, 1, 2},
                {1, 1, 1},
                {2, 3, 5}
        });
        array.Matriz total = a.pivoteoTotal();
        array.Matriz escalado = a.pivoteoEscalado();
        assertTrue(total.esTriangularSuperior());
        assertTrue(escalado.esTriangularSuperior());
        assertEquals(3, total.rango());
        assertEquals(3, escalado.rango());
    }

    @Test void todosLosAlgoritmosDeDeterminante() {
        array.Matriz spd = new array.Matriz(new double[][]{
                {6, 2, 1},
                {2, 5, 2},
                {1, 2, 4}
        });
        BigComplex det = spd.determinanteGauss();
        assertTrue(Complejos.aproximadamenteIguales(det, spd.determinanteLU(), TOL, spd.mathContext()));
        assertTrue(Complejos.aproximadamenteIguales(det, spd.determinanteBareiss(), TOL, spd.mathContext()));
        assertTrue(Complejos.aproximadamenteIguales(det, spd.determinante3x3Sarrus(), TOL, spd.mathContext()));
        assertTrue(Complejos.aproximadamenteIguales(det, spd.determinanteCholesky(), TOL, spd.mathContext()));
        assertTrue(Complejos.aproximadamenteIguales(det, spd.determinanteQR(), TOL, spd.mathContext()));
        assertTrue(Complejos.aproximadamenteIguales(det, spd.determinanteLaplace(), TOL, spd.mathContext()));
        assertTrue(Complejos.aproximadamenteIguales(det, spd.determinantePorBloques(1), TOL, spd.mathContext()));

        array.Matriz singular = new array.Matriz(new double[][]{{1, 2, 3}, {2, 4, 6}, {7, 8, 9}});
        assertTrue(Complejos.esCero(singular.determinanteLU(), TOL, singular.mathContext()));
        assertTrue(Complejos.esCero(singular.determinanteBareiss(), TOL, singular.mathContext()));
        assertTrue(Complejos.esCero(singular.determinante3x3Sarrus(), TOL, singular.mathContext()));
        assertTrue(Complejos.esCero(singular.determinanteQR(), TOL, singular.mathContext()));
    }

    @Test void todosLosAlgoritmosDeInversa() {
        array.Matriz spd = new array.Matriz(new double[][]{
                {5, 1, 0},
                {1, 4, 1},
                {0, 1, 3}
        });
        array.Matriz inv = spd.inversaGaussJordan();
        assertTrue(spd.verificarInversa(spd.inversaLU(), TOL));
        assertTrue(spd.verificarInversa(spd.inversaCholesky(), TOL));
        assertTrue(spd.verificarInversa(spd.inversaPorAdjunta(), TOL));
        assertTrue(spd.verificarInversa(spd.inversaPorBloques(), TOL));
        assertTrue(spd.verificarInversa(spd.inversaNewtonSchulz(TOL, 80), TOL));
        assertTrue(inv.aproximadamenteIgual(spd.inversaLU(), TOL));
        assertTrue(inv.aproximadamenteIgual(spd.inversaCholesky(), TOL));

        array.Matriz uno = new array.Matriz(new double[][]{{4}});
        assertTrue(uno.verificarInversa(uno.inversaPorBloques(), TOL));

        array.Matriz lower = new array.Matriz(new double[][]{{2, 0, 0}, {3, 4, 0}, {1, -2, 5}});
        array.Matriz upper = lower.traspuesta();
        assertTrue(lower.verificarInversa(lower.inversaTriangular(), TOL));
        assertTrue(upper.verificarInversa(upper.inversaTriangular(), TOL));

        // Sherman-Morrison: (A + u v*)^-1
        BigComplex[] u = {Complejos.de(1), Complejos.de(2), Complejos.de(-1)};
        BigComplex[] v = {Complejos.de(0.5), Complejos.de(-1), Complejos.de(2)};
        array.Matriz actualizada = spd.suma(spd.productoExterior(u, v));
        array.Matriz invSM = spd.inversaShermanMorrison(u, v);
        assertTrue(actualizada.verificarInversa(invSM, TOL));
    }

    @Test void todosLosSolversDirectosYBloques() {
        array.Matriz tridSpd = new array.Matriz(new double[][]{
                {4, 1, 0, 0},
                {1, 4, 1, 0},
                {0, 1, 4, 1},
                {0, 0, 1, 4}
        });
        array.Matriz b = array.Matriz.columna(Complejos.de(1), Complejos.de(2), Complejos.de(3), Complejos.de(4));
        array.Matriz xRef = tridSpd.resolver(b);
        assertTrue(tridSpd.verificarSolucionSistema(tridSpd.resolverPorGauss(b), b, TOL));
        assertTrue(tridSpd.verificarSolucionSistema(tridSpd.resolverPorGaussJordan(b), b, TOL));
        assertTrue(tridSpd.verificarSolucionSistema(tridSpd.resolverPorLU(b), b, TOL));
        assertTrue(tridSpd.verificarSolucionSistema(tridSpd.resolverPorCholesky(b), b, TOL));
        assertTrue(tridSpd.verificarSolucionSistema(tridSpd.resolverPorQR(b), b, TOL));
        assertTrue(tridSpd.verificarSolucionSistema(tridSpd.resolverPorCramer(b), b, TOL));
        assertTrue(tridSpd.verificarSolucionSistema(tridSpd.resolverThomas(b), b, TOL));
        assertTrue(tridSpd.verificarSolucionSistema(tridSpd.resolverSistemaPorBloques(b, 2), b, TOL));
        assertTrue(xRef.aproximadamenteIgual(tridSpd.minimosCuadradosSVD(b), TOL));

        // Bloque producto y eliminación por bloques
        array.Matriz b2 = new array.Matriz(new double[][]{{1, 2}, {3, 4}, {5, 6}, {7, 8}});
        assertTrue(tridSpd.producto(b2).aproximadamenteIgual(tridSpd.productoPorBloques(b2, 2), TOL));
        array.Matriz elimBloques = tridSpd.eliminacionGaussPorBloques(2);
        assertTrue(elimBloques.submatriz(2, 4, 0, 2).esNula());
    }

    @Test void factorizacionesQRHouseholderGivensLDLHIndefinidaSVDHessenbergBidiagonal() {
        array.Matriz rect = new array.Matriz(new BigComplex[][]{
                {BigComplex.valueOf(1, 1), BigComplex.valueOf(2, 0)},
                {BigComplex.valueOf(0, 2), BigComplex.valueOf(1, -1)},
                {BigComplex.valueOf(3, -1), BigComplex.valueOf(4, 2)}
        });
        ResultadoQR<array.Matriz> qrH = rect.descomposicionQRHouseholder();
        ResultadoQR<array.Matriz> qrG = rect.descomposicionQRGivens();
        assertTrue(rect.verificarQR(qrH, TOL));
        assertTrue(rect.verificarQR(qrG, TOL));

        // LDL^H en matriz hermítica INDEFINIDA (donde Cholesky falla)
        array.Matriz indefinida = new array.Matriz(new double[][]{
                {2, 1, 0},
                {1, -3, 2},
                {0, 2, 1}
        });
        assertThrows(NoDefinidaPositivaException.class, indefinida::descomposicionCholesky);
        ResultadoLU<array.Matriz> ldl = indefinida.descomposicionLDLH();
        assertTrue(indefinida.aproximadamenteIgual(ldl.l().producto(ldl.u()).producto(ldl.l().adjuntaHermitica()), TOL));
        assertTrue(ldl.u().esDiagonal());

        // SVD en matriz de rango deficiente y matriz nula
        array.Matriz deficiente = new array.Matriz(new double[][]{{1, 2, 3}, {2, 4, 6}, {3, 6, 9}});
        ResultadoSVD<array.Matriz> svd = deficiente.descomposicionSVD();
        assertTrue(deficiente.verificarSVD(svd, new BigDecimal("1E-15")));
        assertEquals(1, deficiente.rangoPorSVD());
        assertTrue(deficiente.normaNuclear().subtract(deficiente.normaFrobenius()).abs().compareTo(new BigDecimal("1E-15")) <= 0);

        array.Matriz cero = array.Matriz.cero(3, 3);
        assertEquals(0, cero.normaEspectral().signum());
        assertEquals(0, cero.normaNuclear().signum());
        assertEquals(0, cero.radioEspectral().signum());
        assertEquals(0, cero.rangoPorSVD());

        // Hessenberg y bidiagonalización
        array.Matriz m4 = new array.Matriz(new double[][]{
                {4, 1, -2, 2},
                {1, 2, 0, 1},
                {-2, 0, 3, -2},
                {2, 1, -2, -1}
        });
        array.Matriz hess = m4.reduccionHessenberg();
        assertTrue(hess.esHessenbergSuperior());
        assertTrue(Complejos.aproximadamenteIguales(m4.traza(), hess.traza(), TOL, m4.mathContext()));
        assertTrue(Complejos.aproximadamenteIguales(m4.determinante(), hess.determinante(), TOL, m4.mathContext()));

        array.Matriz bidiag = rect.bidiagonalizacion();
        assertTrue(bidiag.esBidiagonalSuperior());
        assertTrue(rect.normaFrobenius().subtract(bidiag.normaFrobenius()).abs().compareTo(TOL) <= 0);
    }

    @Test void jacobiPolinomioMinimoCayleyHamiltonYSemejanza() {
        // Matriz simétrica con autovalor repetido -> Jacobi garantiza P ortogonal
        array.Matriz repetida = array.Matriz.identidad(3).productoEscalar(3);
        ResultadoDiagonalizacion<array.Matriz> jac = repetida.diagonalizacionJacobi(TOL, 200);
        assertTrue(repetida.verificarDiagonalizacion(jac, TOL));
        assertTrue(jac.p().esUnitariaAproximadamente(TOL));

        // Polinomio mínimo de 3*I_3 tiene grado 1 (x - 3)
        BigComplex[] minPol = repetida.polinomioMinimo();
        assertEquals(2, minPol.length);
        assertTrue(repetida.evaluarPolinomio(minPol).esNula());

        // I_2 y bloque de Jordan [[1,1],[0,1]] tienen misma traza, det y rango, pero NO son semejantes
        array.Matriz id2 = array.Matriz.identidad(2);
        array.Matriz jordan = new array.Matriz(new double[][]{{1, 1}, {0, 1}});
        assertFalse(id2.esSemejanteA(jordan));

        // Potencia por Cayley-Hamilton
        array.Matriz a = new array.Matriz(new double[][]{{2, 1}, {1, 3}});
        assertTrue(a.potenciaRapida(11).aproximadamenteIgual(a.potenciaPorCayleyHamilton(11), TOL));
        assertTrue(a.potenciaRapida(-3).aproximadamenteIgual(a.potenciaPorCayleyHamilton(-3), TOL));
        assertTrue(a.criterioAutovaloresDefinitud());
        assertFalse(new array.Matriz(new double[][]{{1, 0}, {0, -1}}).criterioAutovaloresDefinitud());
    }

    @Test void funcionesMatricialesPadeLogSignoYFrechet() {
        array.Matriz a = new array.Matriz(new double[][]{{4, 1}, {1, 3}});
        array.Matriz expA = a.exponencialPorPade();
        array.Matriz expNegA = a.opuesta().exponencialPorPade();
        assertTrue(expA.producto(expNegA).aproximadamenteIgual(array.Matriz.identidad(2), new BigDecimal("1E-15")));

        array.Matriz logA = a.logaritmoPrincipal();
        assertTrue(logA.exponencialPorPade().aproximadamenteIgual(a, new BigDecimal("1E-15")));

        array.Matriz sgn = new array.Matriz(new double[][]{{2, 0}, {0, -5}}).signoMatricial();
        assertTrue(sgn.aproximadamenteIgual(new array.Matriz(new double[][]{{1, 0}, {0, -1}}), TOL));

        array.Matriz dir = new array.Matriz(new double[][]{{0, 1}, {-1, 0}});
        array.Matriz frechet = a.derivadaFrechetExponencial(dir);
        BigDecimal h = new BigDecimal("1E-10");
        array.Matriz numerica = a.derivadaNumerica(t -> a.suma(dir.productoEscalar(t)), BigDecimal.ZERO, h);
        // Verificar usando diferencia finita de exp(A + t E)
        array.Matriz dfExp = a.derivadaNumerica(t -> a.suma(dir.productoEscalar(t)).exponencialPorPade(), BigDecimal.ZERO, h);
        assertTrue(frechet.aproximadamenteIgual(dfExp, new BigDecimal("1E-8")));
        assertTrue(numerica.aproximadamenteIgual(dir, new BigDecimal("1E-8")));
    }

    @Test void iterativosKrylovILU0ReductibilidadYCalculo() {
        array.Matriz a = new array.Matriz(new double[][]{{4, 1, 0}, {2, 5, 1}, {0, 1, 3}});
        array.Matriz b = array.Matriz.columna(Complejos.de(1), Complejos.de(2), Complejos.de(3));
        ResultadoIterativo<array.Matriz> bicg = a.BiCG(b, TOL, 100);
        assertTrue(bicg.convergio());
        assertTrue(a.verificarSolucionSistema(bicg.valor(), b, TOL));

        // b = 0 en CG y BiCGSTAB
        array.Matriz spd = new array.Matriz(new double[][]{{4, 1}, {1, 3}});
        array.Matriz bCero = array.Matriz.cero(2, 1);
        assertTrue(spd.gradienteConjugado(bCero, TOL, 20).convergio());
        assertTrue(spd.BiCGSTAB(bCero, TOL, 20).convergio());

        // Lanczos 3 términos + happy breakdown en Arnoldi
        ResultadoQR<array.Matriz> lanczos = spd.Lanczos(2);
        assertTrue(lanczos.r().esTridiagonal());
        assertTrue(lanczos.q().esUnitariaAproximadamente(TOL));
        ResultadoQR<array.Matriz> arnoldiId = array.Matriz.identidad(3).Arnoldi(3);
        assertEquals(1, arnoldiId.q().columnas());
        assertEquals(1, arnoldiId.r().filas());

        // ILU(0) conserva ceros fuera del patrón
        array.Matriz ilu = a.precondicionarLUIncompleta();
        assertTrue(Complejos.esCero(ilu.get(0, 2), TOL, ilu.mathContext()));
        assertTrue(Complejos.esCero(ilu.get(2, 0), TOL, ilu.mathContext()));

        // Reducibilidad dirigida (triangular superior es reducible)
        array.Matriz triangular = new array.Matriz(new double[][]{{1, 1}, {0, 1}});
        assertTrue(triangular.esReducible());
        assertFalse(triangular.esIrreducible());
        assertEquals(2, triangular.componentesFuertementeConexas().size());
        assertTrue(new array.Matriz(new double[][]{{0, 1}, {1, 0}}).esIrreducible());

        // Diferencial del determinante funciona incluso con matriz singular (fórmula de Jacobi)
        array.Matriz sing = new array.Matriz(new double[][]{{1, 0}, {0, 0}});
        array.Matriz dA = new array.Matriz(new double[][]{{0, 0}, {0, 5}});
        assertTrue(Complejos.aproximadamenteIguales(Complejos.de(5), sing.diferencialDeDeterminante(dA), TOL, sing.mathContext()));

        // Distribución estacionaria 1x1
        array.Matriz markov1 = new array.Matriz(new double[][]{{1}});
        assertEquals(markov1, markov1.distribucionEstacionaria());
    }

    @Test void verificadoresRechazanEstructurasInvalidas() {
        array.Matriz a = new array.Matriz(new double[][]{{4, 1}, {1, 3}});
        array.Matriz id = array.Matriz.identidad(2);

        // verificarAutopar rechaza vector nulo y matriz no columna
        assertFalse(a.verificarAutopar(Complejos.de(5), array.Matriz.cero(2, 1), TOL));
        assertFalse(a.verificarAutopar(Complejos.de(5), id, TOL));

        // verificarLU rechaza factores no triangulares aunque PA = LU
        ResultadoLU<array.Matriz> luFalsa = new ResultadoLU<>(id, a, id, 1, BigDecimal.ZERO);
        assertFalse(a.verificarLU(luFalsa, TOL));

        // verificarQR rechaza R no triangular superior aunque Q*R = A
        ResultadoQR<array.Matriz> qrFalsa = new ResultadoQR<>(id, a, BigDecimal.ZERO, BigDecimal.ZERO);
        assertFalse(a.verificarQR(qrFalsa, TOL));

        // verificarCholesky rechaza L no triangular inferior
        ResultadoLU<array.Matriz> chFalsa = new ResultadoLU<>(id, a.raizCuadradaPrincipal(), a.raizCuadradaPrincipal(), 1, BigDecimal.ZERO);
        assertFalse(a.verificarCholesky(chFalsa, TOL));

        // verificarSVD rechaza U no unitaria
        ResultadoSVD<array.Matriz> svdFalsa = new ResultadoSVD<>(a, id, id, BigDecimal.ZERO);
        assertFalse(a.verificarSVD(svdFalsa, TOL));

        // verificarProyector devuelve false en rectangular en lugar de lanzar excepción
        assertFalse(new array.Matriz(2, 3).verificarProyector(TOL));
    }

    @Test void restriccionesDeDominioEn2D3DBooleanaYModular() {
        array.Matriz a = new array.Matriz(new double[][]{{4, 1}, {1, 3}});
        array.Matriz rect = new array.Matriz(2, 3, Complejos.ONE);

        // Escalares no finitos y división por cero y operación elemental por cero
        assertThrows(IllegalArgumentException.class, () -> a.productoEscalar(Double.NaN));
        assertThrows(IllegalArgumentException.class, () -> a.productoEscalar(Double.POSITIVE_INFINITY));
        assertThrows(IllegalArgumentException.class, () -> a.dividirPorEscalar(Double.NaN));
        assertThrows(DivisionPorCeroException.class, () -> a.dividirPorEscalar(0.0));
        assertThrows(DivisionPorCeroException.class, () -> a.multiplicarFila(0, BigComplex.ZERO));
        assertThrows(DivisionPorCeroException.class, () -> a.multiplicarColumna(0, BigComplex.ZERO));
        assertThrows(OperacionNoDefinidaException.class, () -> a.sumarMultiploDeFila(0, 0, BigComplex.ONE));
        assertThrows(OperacionNoDefinidaException.class, () -> a.sumarMultiploDeColumna(1, 1, BigComplex.ONE));
        assertThrows(DimensionMatrizException.class, () -> a.matrizElementalIntercambio(0, 0, 0));

        // MathContext.UNLIMITED rechazado
        assertThrows(IllegalArgumentException.class,
                () -> new array.Matriz(new BigComplex[][]{{BigComplex.ONE}}, MathContext.UNLIMITED, TOL));

        // Conmutador, forma cuadrática, cociente de Rayleigh, congruencia, forma cuadrática no hermítica
        assertThrows(MatrizNoCuadradaException.class, () -> rect.conmutador(rect));
        assertThrows(MatrizNoCuadradaException.class, () -> rect.formaCuadratica(new BigComplex[]{BigComplex.ONE, BigComplex.ONE}));
        assertThrows(MatrizNoCuadradaException.class, () -> rect.cocienteDeRayleigh(new BigComplex[]{BigComplex.ONE, BigComplex.ONE}));
        assertThrows(MatrizSingularException.class, () -> a.transformarPorCongruencia(array.Matriz.cero(2, 2)));
        assertThrows(MatrizNoHermiticaException.class,
                () -> new array.Matriz(new double[][]{{0, -1}, {1, 0}}).reducirFormaCuadratica());

        // Reshape/desvectorizar con negativos, logaritmo/signo en corte de rama
        assertThrows(DimensionMatrizException.class, () -> a.reshape(-2, -2));
        assertThrows(OperacionNoDefinidaException.class, () -> array.Matriz.cero(2, 2).logaritmoPrincipal());
        assertThrows(OperacionNoDefinidaException.class, () -> new array.Matriz(new double[][]{{-1, 0}, {0, 2}}).logaritmoPrincipal());
        assertThrows(OperacionNoDefinidaException.class, () -> new array.Matriz(new double[][]{{0, -1}, {1, 0}}).signoMatricial());

        // Markov: pasos negativos y distribución inválida
        array.Matriz trans = new array.Matriz(new double[][]{{0.5, 0.5}, {0.25, 0.75}});
        assertThrows(IllegalArgumentException.class,
                () -> trans.distribuirTrasPasos(new BigComplex[]{Complejos.de("0.5"), Complejos.de("0.5")}, -1));
        assertThrows(OperacionNoDefinidaException.class,
                () -> trans.distribuirTrasPasos(new BigComplex[]{BigComplex.ONE, BigComplex.ONE}, 1));

        // Grafo: laplaciana normalizada no simétrica y componentesConexas con negativos
        assertThrows(OperacionNoDefinidaException.class, () -> new array.Matriz(new double[][]{{0, 1}, {0, 0}}).laplacianaNormalizada());
        assertThrows(OperacionNoDefinidaException.class, () -> new array.Matriz(new double[][]{{-1, 0}, {0, 1}}).componentesConexas());

        // Diferenciales incompatibles
        assertThrows(DimensionMatrizException.class, () -> a.diferencialDeProducto(rect, a, a));
        assertThrows(DimensionMatrizException.class, () -> a.diferencialDeInversa(rect));

        // 3D: pesos negativos, inversaT no cuadrada, simetría aproximada tras simetrizar
        array.Matriz3D cubico = new array.Matriz3D(new double[][][]{
                {{1, 2}, {3, 4}}, {{5, 6}, {7, 8}}
        });
        assertTrue(cubico.simetrizar().esSimetrica());
        assertThrows(IllegalArgumentException.class,
                () -> cubico.promedioPonderadoEje(0, new BigDecimal[]{BigDecimal.ONE, BigDecimal.valueOf(-0.5)}));
        assertThrows(MatrizNoCuadradaException.class, () -> new array.Matriz3D(2, 2, 3).inversaT());
        assertThrows(IllegalArgumentException.class, () -> cubico.productoEscalar(Double.NaN));

        // MatrizBooleana: clausura transitiva estricta vs reflexivo-transitiva, índices y operaciones
        MatrizBooleana dag = new MatrizBooleana(new boolean[][]{{false, true, false}, {false, false, true}, {false, false, false}});
        MatrizBooleana tc = dag.clausuraTransitiva();
        assertTrue(tc.get(0, 2));
        assertFalse(tc.get(0, 0));
        assertTrue(dag.clausuraReflexivoTransitiva().get(0, 0));
        assertThrows(IndiceMatrizException.class, () -> dag.get(-1, 0));
        assertThrows(MatrizNoCuadradaException.class, () -> MatrizBooleana.cero(2, 3).clausuraTransitiva());

        // MatrizModular: detección real de singulares y primos grandes sin overflow 32-bit
        MatrizModular singMod = new MatrizModular(new int[][]{{1, 2}, {2, 4}}, 5);
        assertThrows(MatrizSingularException.class, singMod::inversa);
        assertThrows(MatrizSingularException.class, () -> MatrizModular.cero(2, 2, 5).inversa());
        assertThrows(IndiceMatrizException.class, () -> singMod.get(5, 0));
        assertThrows(OperacionNoDefinidaException.class,
                () -> singMod.suma(MatrizModular.identidad(2, 7)));

        int primoGrande = 1_000_000_007;
        MatrizModular grande = new MatrizModular(new int[][]{{123456, 789012}, {345678, 901234}}, primoGrande);
        MatrizModular invGrande = grande.inversa();
        assertTrue(grande.verificarInversa(invGrande));
        MatrizModular rhs = new MatrizModular(new int[][]{{1}, {2}}, primoGrande);
        assertEquals(rhs, grande.producto(grande.resolverSistema(rhs)));
    }

    @Test void operacionesConBigIntegerDePrecisionArbitraria() {
        BigInteger diezALa50 = BigInteger.TEN.pow(50);
        BigInteger diezALa20 = BigInteger.TEN.pow(20);

        // Matriz periódica de orden 4: P^4 = I
        array.Matriz rot90 = new array.Matriz(new double[][]{{0, 1}, {-1, 0}});
        assertTrue(array.Matriz.identidad(2).aproximadamenteIgual(rot90.potencia(diezALa50), TOL));
        assertTrue(rot90.aproximadamenteIgual(rot90.potencia(diezALa50.add(BigInteger.ONE)), TOL));
        assertTrue(rot90.opuesta().aproximadamenteIgual(rot90.potenciaNegativa(diezALa50.add(BigInteger.ONE).negate()), TOL));
        assertTrue(rot90.aproximadamenteIgual(rot90.potenciaPorCayleyHamilton(diezALa50.add(BigInteger.ONE)), TOL));
        assertTrue(Complejos.aproximadamenteIguales(Complejos.de(2), rot90.trazaDePotencia(diezALa50), TOL, rot90.mathContext()));

        // Bloque unipotente [[1, 1], [0, 1]]^k = [[1, k], [0, 1]] para k > Long.MAX_VALUE
        lista.Matriz unipotente = new lista.Matriz(new double[][]{{1, 1}, {0, 1}});
        lista.Matriz potGrande = unipotente.potencia(diezALa20);
        assertInstanceOf(lista.Matriz.class, potGrande);
        assertTrue(Complejos.aproximadamenteIguales(BigComplex.valueOf(new BigDecimal(diezALa20)),
                potGrande.get(0, 1), new BigDecimal("1E-10"), unipotente.mathContext()));
        assertTrue(Complejos.aproximadamenteIguales(BigComplex.valueOf(new BigDecimal(diezALa20.negate())),
                unipotente.potencia(diezALa20.negate()).get(0, 1), new BigDecimal("1E-10"), unipotente.mathContext()));
        BigInteger diezALa12 = BigInteger.TEN.pow(12);
        assertTrue(unipotente.potencia(diezALa12).aproximadamenteIgual(
                unipotente.potenciaPorCayleyHamilton(diezALa12), TOL));

        // Escalares BigInteger 2D y 3D
        BigInteger escGrande = BigInteger.TEN.pow(25);
        array.Matriz spd = new array.Matriz(new double[][]{{4, 1}, {1, 3}});
        assertTrue(spd.aproximadamenteIgual(spd.productoEscalar(escGrande).dividirPorEscalar(escGrande), TOL));

        // Raíz k-ésima principal con BigInteger
        array.Matriz diagPot = array.Matriz.diagonal(Complejos.de(1024), Complejos.de(59049));
        assertTrue(array.Matriz.diagonal(Complejos.de(2), Complejos.de(3))
                .aproximadamenteIgual(diagPot.raizKesimaPrincipal(BigInteger.TEN), TOL));
        assertTrue(spd.raizKesimaPrincipal(BigInteger.valueOf(4)).potencia(BigInteger.valueOf(4))
                .aproximadamenteIgual(spd, TOL));

        // Recorridos en grafos y cadenas de Markov con BigInteger
        array.Matriz ciclo2 = new array.Matriz(new double[][]{{0, 1}, {1, 0}});
        assertEquals(array.Matriz.identidad(2), ciclo2.numeroDeRecorridos(diezALa50));
        assertEquals(ciclo2, ciclo2.numeroDeRecorridos(diezALa50.add(BigInteger.ONE)));

        array.Matriz markov = new array.Matriz(new double[][]{{0.5, 0.5}, {0.25, 0.75}});
        array.Matriz dist = markov.distribuirTrasPasos(
                new BigComplex[]{BigComplex.ONE, BigComplex.ZERO}, BigInteger.TEN.pow(30));
        assertTrue(markov.distribucionEstacionaria().aproximadamenteIgual(dist, new BigDecimal("1E-15")));

        // 3D: potenciaElementos, potenciaT, desplazarCiclicamente, rotar90, escalares BigInteger
        array.Matriz3D tI = new array.Matriz3D(new BigComplex[][][]{{{BigComplex.I}}});
        assertTrue(tI.aproximadamenteIgual(tI.potenciaElementos(diezALa50.add(BigInteger.ONE)), TOL));
        assertTrue(tI.aproximadamenteIgual(tI.productoEscalar(escGrande).dividirPorEscalar(escGrande), TOL));

        array.Matriz3D tuboRot = new array.Matriz3D(new double[][][]{
                {{0, 1}, {-1, 0}},
                {{0, 0}, {0, 0}}
        });
        assertTrue(array.Matriz3D.identidadT(2, 2).aproximadamenteIgual(tuboRot.potenciaT(diezALa50), new BigDecimal("1E-15")));
        assertTrue(tuboRot.aproximadamenteIgual(tuboRot.potenciaT(diezALa50.add(BigInteger.ONE)), new BigDecimal("1E-15")));
        assertTrue(tuboRot.potenciaT(BigInteger.valueOf(-1))
                .aproximadamenteIgual(tuboRot.potenciaT(diezALa12.add(BigInteger.ONE).negate()), new BigDecimal("1E-15")));

        array.Matriz3D vol = new array.Matriz3D(new double[][][]{{{1, 2}, {3, 4}}, {{5, 6}, {7, 8}}});
        assertEquals(vol.desplazarCiclicamente(1, 0), vol.desplazarCiclicamente(diezALa50.add(BigInteger.ONE), 0));
        assertEquals(vol.rotar90(1, 1, 2), vol.rotar90(diezALa50.add(BigInteger.ONE), 1, 2));

        // MatrizBooleana y MatrizModular con BigInteger
        MatrizBooleana ciclo3 = new MatrizBooleana(new boolean[][]{
                {false, true, false},
                {false, false, true},
                {true, false, false}
        });
        BigInteger mult3 = BigInteger.valueOf(3).multiply(BigInteger.TEN.pow(40));
        assertEquals(MatrizBooleana.identidad(3), ciclo3.potencia(mult3));
        assertEquals(ciclo3, ciclo3.potencia(mult3.add(BigInteger.ONE)));

        int primo = 1_000_000_007;
        MatrizModular fib = new MatrizModular(new int[][]{{1, 1}, {1, 0}}, primo);
        MatrizModular fibPos = fib.potencia(diezALa50);
        MatrizModular fibNeg = fib.potencia(diezALa50.negate());
        assertEquals(MatrizModular.identidad(2, primo), fibPos.producto(fibNeg));
        assertEquals(fib.productoEscalar(diezALa50.mod(BigInteger.valueOf(primo)).intValueExact()),
                fib.productoEscalar(diezALa50));

        // Validaciones de nulos y rangos en sobrecargas BigInteger
        assertThrows(NullPointerException.class, () -> spd.potencia((BigInteger) null));
        assertThrows(NullPointerException.class, () -> spd.raizKesimaPrincipal((BigInteger) null));
        assertThrows(IllegalArgumentException.class, () -> spd.potenciaNegativa(BigInteger.ZERO));
        assertThrows(IllegalArgumentException.class, () -> spd.potenciaNegativa(BigInteger.ONE));
        assertThrows(IllegalArgumentException.class, () -> spd.raizKesimaPrincipal(BigInteger.ZERO));
        assertThrows(IllegalArgumentException.class, () -> ciclo2.numeroDeRecorridos(BigInteger.valueOf(-1)));
        assertThrows(IllegalArgumentException.class, () -> markov.distribuirTrasPasos(
                new BigComplex[]{Complejos.de("0.5"), Complejos.de("0.5")}, BigInteger.valueOf(-1)));
        assertThrows(IllegalArgumentException.class, () -> ciclo3.potencia(BigInteger.valueOf(-1)));
        assertThrows(NullPointerException.class, () -> fib.potencia((BigInteger) null));
    }
}
