using System;
using System.Linq;
using System.Collections;
using System.Collections.Generic;
using UnityEngine;

public static class FresnelSupport
{
    // Aqui incluimos todas las funciones que tienen que ver con el modelo físico del captador Fresnel.

    public static double CalculoDiaJuliano(double anyo, double mes, double dia)
    {
        // Dias del mes para cada mes de un anyo normal
        int[] tabla = new int[] {31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31};
        // Dias del mes para cada mes de un anyo bisiesto
        int[] tablabisiesto = new int[] {31, 29, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31};
        int suma, i;
        double diajuliano;

        // Calculo del dia juliano segun la fecha proporcionada
        // Utilizamos calendario juliano por su continuidad en el tiempo frente al gregoriano

        // Comprobacion de si el anyo es bisiesto
        // En C# los arrays empiezan con indice 0
        if( anyo % 4 == 0 && ( anyo % 100 > 0 || anyo % 400 == 0 ))
        {
            /*See:
            https://learn.microsoft.com/en-us/office/troubleshoot/excel/determine-a-leap-year
            for an explanation of this method. */
            tabla[1] = tablabisiesto[1];
        }
        suma = 0;

        // Calculo del dia juliano
        for(i = 0; i < mes - 1; i++) // Ojo a ver si el mes es el correcto
        {
            suma = suma + tabla[i];
        }

        return diajuliano = suma + dia;
    }

    public static double CalculoAnguloDiario(double Diajuliano)
    {
        double anguloDiario;

        return anguloDiario = (2*Math.PI/365)*(Diajuliano - 1);
    }

    public static double CalculoHoraSolar(  double hora_HoraSolar,
                                            double minuto_HoraSolar,
                                            double mes_HoraSolar,
                                            double angulodiario_HoraSolar)
    {
        double Longitudmeridianocentralhuso, diferenciaporposicion, diferenciapormes, diferenciatotal;
        double horaactualoficial, Et, Ts;

        horaactualoficial = hora_HoraSolar;

        // Hora oficial en decimal
        horaactualoficial = horaactualoficial + minuto_HoraSolar/60;
        Longitudmeridianocentralhuso = 0;   // Meridiano de Greenwich

        // diferencia por posición en minutos
        diferenciaporposicion = Math.Abs((Fresnel.Longitud - Longitudmeridianocentralhuso)*4);

        // diferencia por horario de verano        
        if(mes_HoraSolar < 4 || mes_HoraSolar > 10)
            diferenciapormes = 60;  // 1 hora si no estamos entre abril y octubre
        else
            diferenciapormes = 120; // 2 horas entre abril y octubre

        // Ecuación del tiempo
        Et = (0.000075+0.001868*Math.Cos(angulodiario_HoraSolar)
            - 0.032077*Math.Sin(angulodiario_HoraSolar)
            - 0.014615*Math.Cos(2*angulodiario_HoraSolar)
            - 0.04089*Math.Sin(2*angulodiario_HoraSolar))*229.18; //En minutos

        // diferencia total en minutos
        diferenciatotal = diferenciapormes + diferenciaporposicion - Et;

        return Ts = horaactualoficial - (diferenciatotal/60);
    }

    public static double eficienciaGeoYSombras( double AnguloDiario_EficienciaGeoYSombras,
                                                double Ts_EficienciaGeoYSombras)
    {
        double[][]  resultadoVectorPosicionEspejos,
                    resultadoCalculoInclinacionEspejos,
                    resultadoCalculoEficienciaGeometrica;
        double[,]   r2d;
        double[]    alpha, theta, beta, kappa, inclinacion, factorsombra,
                    resultadoAzimut, eficienciageometrica, i2d, i3d, r2d0, r2d1;
        double      modi2d, gamma, Pps, alturasolar, azimut, Factorsombra;
        int         numeroFilasEspejos, j;

        // Definición de posición por fila espejos y otros datos físicos de la planta
        double[] XE = {-3.5, -2.8, -2.1, -1.4, -0.7, 0, 0.7, 1.4, 2.1, 2.8, 3.5};
        //private double Xtubo = 0;
        double Anchuraespejos = 0.25;
        int Ytubo = 4, Areatotal = 352, longitudPlanta = 64;

        numeroFilasEspejos = XE.Length;
        r2d0 = new double[numeroFilasEspejos];
        r2d1 = new double[numeroFilasEspejos];
        r2d = new double[2, numeroFilasEspejos];

        resultadoAzimut = CalculoAzimut(Ts_EficienciaGeoYSombras);
        alturasolar = resultadoAzimut[0];
        azimut      = resultadoAzimut[1];

        resultadoVectorPosicionEspejos = CalculoVectorPosicion2DEspejos(alturasolar, azimut, XE, Ytubo);
        i2d     = resultadoVectorPosicionEspejos[0];
        i3d     = resultadoVectorPosicionEspejos[1];
        r2d0    = resultadoVectorPosicionEspejos[2];
        r2d1    = resultadoVectorPosicionEspejos[3];
        modi2d  = resultadoVectorPosicionEspejos[4][0];
        gamma   = resultadoVectorPosicionEspejos[5][0];
        for(j = 0; j < r2d0.Length; j++)
        {
            r2d[0, j] = r2d0[j];
            r2d[1, j] = r2d1[j];
        }

        resultadoCalculoInclinacionEspejos = CalculoInclinacionEspejos(XE, i2d, r2d, modi2d, gamma);
        alpha       = resultadoCalculoInclinacionEspejos[0];
        theta       = resultadoCalculoInclinacionEspejos[1];
        beta        = resultadoCalculoInclinacionEspejos[2];
        kappa       = resultadoCalculoInclinacionEspejos[3];
        inclinacion = resultadoCalculoInclinacionEspejos[4];
        factorsombra = resultadoCalculoInclinacionEspejos[5];

        factorsombra = CalculoFactorSombra(XE, inclinacion, Anchuraespejos, gamma, factorsombra);

        resultadoCalculoEficienciaGeometrica = CalculoEficienciaGeometrica(factorsombra, Areatotal, inclinacion, kappa, gamma);
        Pps                     = resultadoCalculoEficienciaGeometrica[0][0];
        eficienciageometrica    = resultadoCalculoEficienciaGeometrica[1];

        Factorsombra = CalculoParteSombreada(inclinacion, alturasolar, i3d, longitudPlanta, Ytubo, eficienciageometrica, Pps, azimut, XE);

        return Factorsombra;
    }

    private static double[] CalculoAzimut(double Ts)
    {
        // Compmutes the azimuth and "solar height" for given data "solar time"
        double[]    resultado;
        double      angulodiario = Fresnel.angulodiario1;  // This is to be updated on every iteration (in fact, only when angulodiario changes)
        double      alturasolar, azimut, sinazimut, declinacion, anghorario, latitud;

        latitud = Fresnel.Latitud;

        // declinación calculada por Spencer 
        declinacion =   0.006918 - 0.399912*Math.Cos(angulodiario)
                        + 0.070257*Math.Sin(angulodiario)
                        - 0.006758*Math.Cos(2*angulodiario)
                        + 0.000907*Math.Sin(2*angulodiario)
                        - 0.002697*Math.Cos(3*angulodiario)
                        + 0.00148*Math.Sin(3*angulodiario);

        // ángulo horario                                        
        anghorario = ((Ts - 12)*15)*(Math.PI/180); // en radianes

        // cálculo de la altura y azimut solar                   
        alturasolar = Math.Asin(Math.Sin(declinacion)*Math.Sin((latitud*Math.PI)/180)
                    + Math.Cos(declinacion)*Math.Cos((latitud*Math.PI)/180)*Math.Cos(anghorario));
                
        // El cociente puede salirse ligeramente de [-1, 1] por redondeo (p. ej. cerca del mediodía
        // solar); sin acotarlo, Acos devuelve NaN y el NaN se propaga a todas las temperaturas.
        double cosazimut = (Math.Sin(alturasolar)*Math.Sin((latitud*Math.PI)/180)
                    - Math.Sin(declinacion))/(Math.Cos(alturasolar)*Math.Cos((latitud*Math.PI)/180));
        azimut      = Math.Acos(Math.Max(-1.0, Math.Min(1.0, cosazimut)));

        // Cálculo del signo del azimut solar                     
        sinazimut = (Math.Cos(declinacion)*Math.Sin(anghorario))/(Math.Cos(alturasolar));

        // si la cantidad es positiva el ángulo es negativo                
        if(sinazimut > 0) azimut = - azimut;

        return resultado = new double[] {alturasolar, azimut};
    }

    private static double[][] CalculoVectorPosicion2DEspejos(double alturasolar, double azimut, double[] XE, int Ytubo)
    {
        double[][]  resultado;
        double[]    i2d, i3d, r2d0, r2d1;
        double      oriplanta = Fresnel.oriplanta;
        double      gamma, modi2d;
        int         numeroFilasEspejos, j;

        numeroFilasEspejos  = XE.Length; // This is not changing (for this Solar plant)
        resultado           = new double[6][];
        r2d0                = new double[numeroFilasEspejos];
        r2d1                = new double[numeroFilasEspejos];
        i2d                 = new double[2];
        i3d                 = new double[3];

        // Modelo 2D, cálculo del vector i2d solar
        // No usamos vectores, sino arrays
        // azimut == 0 (sol exactamente en el meridiano) entra en la primera rama: antes no entraba
        // en ninguna, i2d quedaba a cero y gamma = Atan(0/0) = NaN.
        if(azimut >= 0)
        {
            i2d = new double[] {Math.Cos(alturasolar)*Math.Cos(azimut + oriplanta), Math.Sin(alturasolar)};
            i3d = new double[] {i2d[0], i2d[1], Math.Cos(alturasolar)*Math.Sin(azimut + oriplanta)};
        }
        else if(azimut<0 && Math.Abs(azimut)<=oriplanta)
        {
            i2d = new double[] {Math.Cos(alturasolar)*Math.Cos(oriplanta - Math.Abs(azimut)), Math.Sin(alturasolar)};
            i3d = new double[] {i2d[0], i2d[1], Math.Cos(alturasolar)*Math.Sin(oriplanta - Math.Abs(azimut))};
        }
        else if(azimut<0 && Math.Abs(azimut)>oriplanta)
        {
            i2d = new double[] {Math.Cos(alturasolar)*Math.Cos(Math.Abs(azimut) - oriplanta), Math.Sin(alturasolar)};
            i3d = new double[] {i2d[0], i2d[1], Math.Cos(alturasolar)*Math.Sin(Math.Abs(azimut) - oriplanta)};
        }

        // Sol al norte del eje longitudinal (i2d[0] < 0; en verano, a primera y última hora). Las fórmulas
        // que siguen solo valen con el sol al sur: gamma = Atan(...) saldría negativo, las filas 1 a 6 se
        // orientarían mal y aparecerían sombras inexistentes. El campo de espejos es simétrico respecto
        // al tubo, así que el factor de sombra es el mismo que con el sol reflejado al otro lado.
        // El modelo original no lo tenía en cuenta: con opticaLegacy se reproduce su resultado.
        if(!Fresnel.opticaLegacy) i2d[0] = Math.Abs(i2d[0]);

        modi2d = Math.Sqrt(Math.Pow(i2d[0], 2) + Math.Pow(i2d[1], 2));
        
        // Normalización de i3d. El módulo se calcula una sola vez: antes se recalculaba dentro del
        // bucle con componentes ya normalizadas (inocuo solo porque i3d ya es unitario).
        double modi3d = Math.Sqrt(i3d[0]*i3d[0] + i3d[1]*i3d[1] + i3d[2]*i3d[2]);
        for(j = 0; j < i3d.Length; j++)
        {
            i3d[j] = i3d[j]/modi3d;
        }

        gamma = Math.Atan(i2d[1]/i2d[0]);

        if(alturasolar <= 0) gamma = 0; //gamma=alturasolar;

        // Cálculo del vector r2d de posiciones de espejos.
        for(j = 0; j < numeroFilasEspejos; j++)
        {
            r2d0[j] = - XE[j]/Math.Sqrt(Math.Pow(XE[j], 2) + Math.Pow(Ytubo, 2));
            r2d1[j] = Ytubo/Math.Sqrt(Math.Pow(XE[j], 2) + Math.Pow(Ytubo, 2));
        }

        resultado[0] = i2d;
        resultado[1] = i3d;
        resultado[2] = r2d0; // r2d.CopyTo(resultado, 2);
        resultado[3] = r2d1;
        resultado[4] = new double[] {modi2d};
        resultado[5] = new double[] {gamma};

        return resultado;
    }

    private static double[][] CalculoInclinacionEspejos(double[] XE, double[] i2d, double[,] r2d, double modi2d, double gamma)
    {
        // Cálculo del ángulo que forma cada espejo con la horizontal beta.

        double[][]  resultado;
        double[]    alpha, theta, beta, kappa, inclinacion, factorsombra;
        int         numeroFilasEspejos = XE.Length, j;

        resultado   = new double[6][];
        alpha       = new double[numeroFilasEspejos]; theta         = new double[numeroFilasEspejos];
        beta        = new double[numeroFilasEspejos]; kappa         = new double[numeroFilasEspejos];
        inclinacion = new double[numeroFilasEspejos]; factorsombra  = new double[numeroFilasEspejos];

        for(j = 0; j < numeroFilasEspejos; j++)
        {
            beta[j] = Math.Atan(r2d[1, j]/Math.Abs(r2d[0, j]));
        }

        // Cálculo del ángulo alpha y theta
        for(j = 0; j < numeroFilasEspejos; j++)
        {
            alpha[j] = Math.Acos((r2d[0, j]*i2d[0] + r2d[1, j]*i2d[1])/modi2d);
            theta[j] = alpha[j]/2;
        }

        // Distintos casos, para cada espejo, primero para las 
        // primeras 5 filas. Cálculo de inclinación
        for(j = 0; j < beta.Length; j++)
        {
            inclinacion[j]  = 1;
            factorsombra[j] = 0;    // Inicializacion de factorsombra. Lo usamos mas adelante.
            kappa[j]        = 1;    // Inicializacion de kappa. Lo usamos mas adelante.
        }

        for(j = 0; j<5; j++)
        {
            if(gamma >= beta[j])
            {
                inclinacion[j] = Math.PI/2 - beta[j] - theta[j];
            }
            if(gamma < beta[j])
            {
                inclinacion[j] = Math.PI/2 - beta[j] + theta[j];
            }
        }
        inclinacion[5] = theta[5];
        for(j = 6; j < numeroFilasEspejos; j++)
        {
            inclinacion[j] = beta[j] + theta[j] - Math.PI/2;
        }

        resultado[0] = alpha;
        resultado[1] = theta;
        resultado[2] = beta;
        resultado[3] = kappa;
        resultado[4] = inclinacion;
        resultado[5] = factorsombra;

        return resultado;
    }

    private static double[] CalculoFactorSombra(double[] XE,
                                                double[] inclinacion,
                                                double Anchuraespejos,
                                                double gamma,
                                                double[] factorsombra)
    {
        // Una vez calculados los ángulos necesarios, se calculan
        // los factores de sombra y la eficiencia geométrica

        double[]    D, E;
        double      Pii, pj, dx, dy, modulo, w, a, b;
        int         j, k;

        for(k = 0; k < 10; k++)   // ¿Por que se hacen 10 iteraciones?
        {
            j = k + 1;
            Pii = inclinacion[k];
            pj = inclinacion[j];
            
            // analizamos los casos:
            // 1º Si ambas inclinaciones son positivas
            // 2º Si la primera positiva y la segunda negativa
            // 3º Si las dos son negativas
            if(Pii > 0 && pj > 0)
            {
                D = new double[] {XE[j] - Anchuraespejos*Math.Cos(pj), Anchuraespejos*Math.Sin(pj)};
                E = new double[] {XE[k] + Anchuraespejos*Math.Cos(Pii), -Anchuraespejos*Math.Sin(Pii)};
                
                // ángulo w
                dx  = Math.Abs(D[0] - E[0]);
                dy  = Math.Abs(D[1] - E[1]);
                modulo = Math.Sqrt(Math.Pow(dx, 2) + Math.Pow(dy, 2));
                w   = Math.Atan(dy/dx);
                a   = w - gamma;
                b   = Pii + gamma;

                if(gamma < w)
                {
                    factorsombra[k] = modulo*Math.Sin(a)/Math.Sin(b);
                }
            }
            if(Pii > 0 && pj < 0)
            {
                D = new double[] {XE[j] + Anchuraespejos*Math.Cos(pj), Anchuraespejos*Math.Sin(pj)};
                E = new double[] {XE[k] + Anchuraespejos*Math.Cos(Pii), -Anchuraespejos*Math.Sin(Pii)};
                
                // ángulo w
                dx  = Math.Abs(D[0] - E[0]);
                dy  = Math.Abs(D[1] - E[1]);
                modulo = Math.Sqrt(Math.Pow(dx, 2) + Math.Pow(dy, 2));
                w   = Math.Atan(dy/dx);
                a   = w - gamma;
                b   = Pii + gamma;

                if(gamma < w)
                {
                    factorsombra[k] = modulo*Math.Sin(a)/Math.Sin(b);
                }
            }
            if(Pii < 0 && pj < 0)
            {
                factorsombra[k] = 0;
            }
        }

        return factorsombra;
    }

    private static double[][] CalculoEficienciaGeometrica(  double[] factorsombra,
                                                            int Areatotal,
                                                            double[] inclinacion,
                                                            double[] kappa,
                                                            double gamma)
    {
        double[][]  resultado;
        double[]    eficienciageometrica;
        double      Pps;
        int         j;

        eficienciageometrica    = new double[kappa.Length];
        resultado               = new double[2][];

        for (j = 0; j < factorsombra.Length; j++)
        {
            factorsombra[j] = Math.Abs(factorsombra[j])*32;
        }
        Pps = 1 - factorsombra.Sum()/Areatotal;
        
        // Se halla ahora la parte del tubo que está
        // en sombra. Angulo kappa
        for(j = 0; j < 11; j++)
        {
            if(inclinacion[j] > 0)
            {
                kappa[j] = Math.PI/2 - gamma - inclinacion[j];
            }
            if(inclinacion[j] < 0)
            {
                kappa[j] = Math.PI/2 + inclinacion[j] - gamma;
            }
        }
        for (j = 0; j < kappa.Length; j++)
        {
            eficienciageometrica[j] = Math.Abs(Math.Cos(kappa[j]));
        }

        resultado[0] = new double[] {Pps};
        resultado[1] = eficienciageometrica;

        return resultado;
    }

    private static double CalculoParteSombreada(double[] inclinacion,
                                                double alturasolar,
                                                double[] i3d,
                                                int longitudPlanta,
                                                double Ytubo,
                                                double[] eficienciageometrica,
                                                double Pps, double azimut, double[] XE)
    {
        double[,]   ene, C;
        double[]    aux, ff, partesombra;
        double      Factorsombra, tubosombra, fulit, Eficienciatubosombra;
        int         ZR, j;
        int         numeroFilasEspejos = XE.Length;

        ene         = new double[3, numeroFilasEspejos];
        C           = new double[3, numeroFilasEspejos];
        ff          = new double[numeroFilasEspejos];
        partesombra = new double[numeroFilasEspejos];

        // Modelo 3D, parte del tubo que está en sombra
        for(j = 0; j < numeroFilasEspejos; j++) // Justificar por que 11 iteraciones aqui
        {
            ene[0, j] = Math.Sin(inclinacion[j]);
            ene[1, j] = Math.Cos(inclinacion[j]);
            ene[2, j] = 0;
        }

        if(azimut > 0) ZR = longitudPlanta;
        else ZR = 0;

        for(j = 0; j < numeroFilasEspejos; j++)
        {
            aux = new double[] {ene[0, j], ene[1, j], ene[2, j]};
            double[] producto = CrossProduct3D(i3d, aux);   // Una sola vez por fila (antes, tres)
            C[0, j]    = producto[0];
            C[1, j]    = producto[1];
            C[2, j]    = producto[2];
            ff[j]   = Math.Pow((C[0, j]/Math.Cos(inclinacion[j])), 2); // Explicar por que C[0]
            partesombra[j] = ZR - Math.Sqrt((Math.Pow(XE[j], 2) + Math.Pow(Ytubo, 2))*ff[j]/(1 - ff[j]));
        }
        fulit = partesombra.Average();
        
        // Comprobamos si hay sombra efectivamente o no.
        // Antes eran dos 'if' independientes y el 'else' final pertenecía solo al segundo: con
        // ZR == 0 (tarde, azimut <= 0) la sombra calculada se sobrescribía con 0 y el extremo del
        // tubo en sombra no se tenía en cuenta por la tarde.
        if(ZR == 0)
        {
            tubosombra = Math.Abs(fulit/longitudPlanta);
        }
        else if(ZR == longitudPlanta)
        {
            tubosombra = (longitudPlanta - fulit)/longitudPlanta;
        }
        // Hay que poner una alternativa, pues no es posible que tubosombra no tome ningun valor.
        // Vamos a considerar que, si no se da ninguno de los dos casos previos, tubosombra = 0;
        else tubosombra = 0;

        Eficienciatubosombra = 1 - tubosombra;

        if(Eficienciatubosombra > 1)
        {
            Eficienciatubosombra = 1;
        }
        if(Eficienciatubosombra < 0)
        {
            Eficienciatubosombra = 0;
        }

        Factorsombra = Eficienciatubosombra*eficienciageometrica.Max()*Pps;
        if(Factorsombra < 0 || alturasolar < 0)
        {
            Factorsombra = 0;
        }
        if(Factorsombra > 1)
        {
            Factorsombra = 1;
        }

        return Factorsombra;
    }

    private static double[] CrossProduct3D(double[] a, double[] b)
    {   // Performs cross-product for 3D arrays (not necessarily vectors, that's the point)
        double[] result = new double[3];
        result[0] = a[1] * b[2] - a[2] * b[1];
        result[1] = a[2] * b[0] - a[0] * b[2];
        result[2] = a[0] * b[1] - a[1] * b[0];
        return result;
    }

    // ---------------------------------------------------------------------------------------------
    //  Modelo térmico
    // ---------------------------------------------------------------------------------------------

    // Límites de los tramos del lazo (índices de los trozos discretos):
    //   [0, 64)    tubo absorbedor dentro del captador (recibe radiación)
    //   [64, 135)  tubería metálica al aire fuera del captador (su metal se actualiza)
    //   [135, 254) resto del circuito: el metal se mantiene a su temperatura inicial
    //   Pérdidas: [64, 165) tubería al aire; [165, 254) resto del circuito.
    const int FinTramoMetalTuberia = 135;
    const int FinTramoPerdidasTuberia = 165;

    // Buffers de trabajo reutilizados entre llamadas. CalculoTemperatura se llama en cada
    // FixedUpdate: reservar memoria nueva en cada paso generaba ~39 kB de basura por paso.
    static double[] bufHl = new double[0], bufPf = new double[0], bufCf = new double[0],
                    bufHt = new double[0], bufTfSinCorregir = new double[0];

    static void AseguraBuffers(int n)
    {
        if(bufHl.Length == n) return;
        bufHl = new double[n]; bufPf = new double[n]; bufCf = new double[n];
        bufHt = new double[n]; bufTfSinCorregir = new double[n];
    }

    public static double[,] CalculoTemperatura( double[] TactualMetal_CalcTemp,
                                                double[] TactualFluido_CalcTemp,
                                                double Tambiente_CalcTemp,
                                                double I_CalcTemp,
                                                double Factorsombra_CalcTemp,
                                                double Caudal_CalcTemp,
                                                double Eficienciamedia_CalcTemp,
                                                double Porcentajetubo)
    // Versión original de la API: devuelve una matriz nueva [2, n] con el metal en la fila 0 y
    // el fluido en la fila 1, sin modificar las entradas. Se mantiene por compatibilidad; la
    // simulación usa CalculoTemperaturaEnSitio, que trabaja sobre los propios vectores.
    {
        int n = TactualFluido_CalcTemp.Length;
        double[] Tm = (double[])TactualMetal_CalcTemp.Clone();
        double[] Tf = (double[])TactualFluido_CalcTemp.Clone();
        CalculoTemperaturaEnSitio(Tm, Tf, Tambiente_CalcTemp, I_CalcTemp, Factorsombra_CalcTemp,
                           Caudal_CalcTemp, Eficienciamedia_CalcTemp, Porcentajetubo);
        double[,] resultado = new double[2, n];
        for(int i = 0; i < n; i++)
        {
            resultado[0, i] = Tm[i];
            resultado[1, i] = Tf[i];
        }
        return resultado;
    }

    public static void CalculoTemperaturaEnSitio(   double[] Tmetal,
                                                    double[] Tfluido,
                                                    double Tambiente,
                                                    double I,
                                                    double Factorsombra,
                                                    double Caudal,
                                                    double Eficienciamedia,
                                                    double Porcentajetubo)
    // Avanza un paso de integración (Fresnel.tint) actualizando Tmetal y Tfluido en el sitio.
    // Los dos vectores tienen un valor por trozo discreto del lazo; el resto de parámetros se
    // suponen constantes en toda la longitud del sistema.
    // Todos los términos de la derecha se evalúan con las temperaturas del instante anterior
    // (esquema explícito), igual que en la versión que devolvía una matriz nueva.
    {
        int N = Tfluido.Length;
        int nCaptador = Fresnel.numeroPartesDiscretasTuboCaptador;
        if(Tmetal.Length != N)
            throw new ArgumentException("Tmetal y Tfluido deben tener la misma longitud");
        if(N < FinTramoPerdidasTuberia)
            throw new ArgumentException("El lazo debe tener al menos " + FinTramoPerdidasTuberia + " trozos");

        double Af = Fresnel.Af, Af2 = Fresnel.Af2, Am = Fresnel.Am, Am2 = Fresnel.Am2;
        double G = Fresnel.G, L = Fresnel.L, L2 = Fresnel.L2;
        double tint = Fresnel.tint;

        AseguraBuffers(N);
        double[] Hl = bufHl, pf = bufPf, Cf = bufCf, Ht = bufHt, TfSinCorregir = bufTfSinCorregir;

        // Coeficientes de pérdidas: en el captador dependen de la temperatura del metal y en
        // el resto del lazo de la del fluido.
        CalculoPerdidasMetal(Tmetal, Tfluido, nCaptador, Tambiente, Hl);

        // Ajuste de caudal heredado del modelo original: con caudal < 0.5 m3/h las propiedades
        // se calculan con 10 veces el caudal y el transporte usa 0.35 m3/h.
        double caudalPropiedades = Caudal;
        if(Caudal < 0.5)
        {
            caudalPropiedades = Caudal*10;
            Caudal = 0.35;
        }
        CalculoCaracteristicasDelFluido(Tfluido, caudalPropiedades, pf, Cf, Ht);

        // se pasa el caudal de m3/h a m3/s dividiendo por 3600
        double q = Caudal / 3600;

        // Radiación efectiva: solo llega a las partes activas (el captador).
        double radiacionCaptador = I*G*Eficienciamedia*Factorsombra*Porcentajetubo;
        double kMetal  = tint/(Fresnel.pm*Fresnel.Cm*Am);
        double kMetal2 = tint/(Fresnel.pm*Fresnel.Cm*Am2);

        // Pasos 1 y 2 (metal y fluido sin transporte). Ambos usan solo el trozo n del instante
        // anterior, así que se pueden escribir en el sitio una vez calculados los dos.
        for(int n = 0; n < nCaptador; n++)
        {
            double tm = Tmetal[n], tf = Tfluido[n];
            TfSinCorregir[n] = tf + ((L*Ht[n]*tint)/(Af*pf[n]*Cf[n]))*(tm - tf);
            Tmetal[n] = tm + kMetal*(radiacionCaptador - Hl[n]*G*(tm - Tambiente) - L*Ht[n]*(tm - tf));
        }
        for(int n = nCaptador; n < N; n++)
        {
            double tm = Tmetal[n], tf = Tfluido[n];
            TfSinCorregir[n] = tf - L2*Hl[n]*(tf - Tambiente)*tint/(Af2*pf[n]*Cf[n]);
            if(n < FinTramoMetalTuberia)
                Tmetal[n] = tm + kMetal2*(0 - Hl[n]*Math.PI*0.16*(tm - Tambiente)*0.1
                                          - L2*0.01*Ht[n]*(tm - tf));
            // n >= FinTramoMetalTuberia: el metal no se actualiza.
        }

        // Paso 3: corrección con la energía transportada por el caudal (esquema upwind).
        // El primer trozo no tiene vecino aguas arriba: el llamador impone la temperatura de entrada.
        // incx es 1 en el captador y 0.9 fuera; se evalúa en n-1, como en el modelo original.
        Tfluido[0] = TfSinCorregir[0];
        double cCaptador = (q*tint)/Af;
        for(int n = 1; n < nCaptador; n++)
            Tfluido[n] = TfSinCorregir[n] - cCaptador*(TfSinCorregir[n] - TfSinCorregir[n-1]);
        for(int n = nCaptador; n < N; n++)
        {
            double incx = (n - 1 < nCaptador) ? 1 : 0.9;
            Tfluido[n] = TfSinCorregir[n] - (q*tint)/(Af2*incx)*(TfSinCorregir[n] - TfSinCorregir[n-1]);
        }
    }

    public static double[,] CalculoCaracteristicasDelFluido(double[] Taceite, double Caudal1)
    {
        // Versión original de la API: devuelve una matriz [3, n] con pf, Cf y Ht por filas.
        int n = Taceite.Length;
        double[] pf = new double[n], Cf = new double[n], Ht = new double[n];
        CalculoCaracteristicasDelFluido(Taceite, Caudal1, pf, Cf, Ht);
        double[,] resultado = new double[3, n];
        for(int l = 0; l < n; l++)
        {
            resultado[0, l] = pf[l];
            resultado[1, l] = Cf[l];
            resultado[2, l] = Ht[l];
        }
        return resultado;
    }

    public static void CalculoCaracteristicasDelFluido(double[] T, double Caudal1, double[] pf, double[] Cf, double[] Ht)
    {
        // Cálculo de las características físicas y termodinámicas del fluido, así
        // como el coeficiente de calor por convección metal-fluido de cada trozo
        // en que se ha dividido el lazo de colectores.
        //
        // El cálculo se hace mediante ecuaciones ajustadas por mínimos cuadrados
        // con datos del fabricante (polinomios evaluados por Horner).
        //
        // Entradas:
        //    - Temperatura del fluido [ºC]
        //    - caudal                 [m3/h]
        // Salidas (vectores proporcionados por el llamador):
        //    - densidad pf [kg/m3]
        //    - Calor específico Cf [J/(kgºC)]
        //    - Coeficiente de transmisión de calor por convección metal-fluido Ht [W/(m2ºC)]
        //      Ht = Hv(T)*(caudal/3600)^0.8, donde Hv agrupa el resto de dependencias de T.

        // El factor de caudal es el mismo para todos los trozos: se calcula una sola vez.
        double factorCaudal = Math.Pow(Caudal1/3600, 0.8);

        for(int l = 0; l < T.Length; l++)
        {
            double t = T[l];
            pf[l] = (- 0.002549807548*t - 0.202618731192)*t + 1003.917572929273;
            Cf[l] = (((0.000000516739*t - 0.000156862606)*t + 0.027679455287)*t - 1.626420964922)*t
                    + 4207.403959277281;
            double Hv = (((0.000000001338864e5*t - 0.000000778905228e5)*t + 0.000187251179615e5)*t
                        - 0.025731157369768e5)*t + 4.108383857418933e5;
            Ht[l] = Hv*factorCaudal;
        }
    }

    public static double[] CalculoPerdidasMetal(double[] T, double Tambiente)
    {
        // Versión original de la API: T contiene, para cada trozo, la temperatura que determina
        // sus pérdidas (metal en el captador, fluido en el resto).
        double[] Hl = new double[T.Length];
        CalculoPerdidasMetal(T, T, Fresnel.numeroPartesDiscretasTuboCaptador, Tambiente, Hl);
        return Hl;
    }

    static void CalculoPerdidasMetal(double[] Tmetal, double[] Tfluido, int nCaptador, double Tambiente, double[] Hl)
    {
        // Cálculo del coeficiente de pérdidas metal-ambiente para cada trozo de tubo.
        //  - Captador [0, nCaptador): por m2 de espejo, función de la temperatura del metal.
        //  - Tubería al aire [nCaptador, 165): función de la temperatura del fluido.
        //  - Resto del circuito [165, n): constante.
        //  Salida: coeficiente de pérdidas metal-ambiente [W/(m2ºC)]

        const double Sup = 64*11*0.5;   // Superficie de espejo de referencia [m2]
        int N = Tmetal.Length;

        for(int m = 0; m < nCaptador; m++)
            Hl[m] = (0.45659247191149893/Sup)*(Tmetal[m] - Tambiente) - 1.062045206593238/Sup;
        for(int m = nCaptador; m < FinTramoPerdidasTuberia; m++)
            Hl[m] = 0.0140251565842975*(Tfluido[m] - Tambiente)*0.09 + 7.328725247698581*0.09;
        for(int m = FinTramoPerdidasTuberia; m < N; m++)
            Hl[m] = 0.290223*5;
    }
}
