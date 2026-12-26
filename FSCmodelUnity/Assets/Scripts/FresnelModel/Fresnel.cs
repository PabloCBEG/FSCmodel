using UnityEngine;
using System;
using System.Globalization;
using System.IO;

//  Código de inicialización de parámetros y variables y asignación de valores.

public static class Fresnel
{
    // Aqui tengo que incluir todo lo previo al bucle de simulacion. Va a ser el Setup del proyecto.

    /////////////////////////////////////
    //  Variables para el Setup
    /////////////////////////////////////
    public static int numeroperiodosint, k1;
    public static double    diajuliano1, angulodiario1, factorsombra1, dia1, mes1, anyo1,
                            irradiancia1, tambiente1, q1, Ts1;
    public static double tiempomax, Ntotal, tactualizacion, incrtiempo;
    public static double[] caudal1, Tentrada1, Tsalida1, I1, Tambiente1, minuto1, hora1;
    public static double[] Tf, Tm;
    public static string[,] DatosExperimentales;

    /////////////////////////////////////
    //  Variables para Inicializacion
    /////////////////////////////////////
    public static double Latitud, oriplanta, Longitud, Eficienciamedia, horacomienzo;
    public static int incrementodetiempo, tacteficiencias, tiempoderepresentacion;
    public static double tint, dt, reext, diametrointeriortubo, diametroexteriortubo,
                        diametrointeriortubo2, diametroexteriortubo2;
    public static float Absortancia, Transmisividad, Reflectividad, Reflectividadsecundaria,
                        factorensuciamiento1, factorensuciamiento2;
    public static long tiemposimulacion;
    public static double Af, Am, G, L, pm, Cm, Am2, Af2, L2;
    public static int anyo, mes, dia, i;
    public static int numeroPartesDiscretasSistema = 254;
    public static int numeroPartesDiscretasTuboCaptador = 64;

    // Ruta del fichero de medidas. Si es null se usa Assets/DataFiles/datosMedidos.csv del propio
    // proyecto (antes era una ruta absoluta de Windows que apuntaba a otro proyecto).
    public static string rutaDatosMedidos = null;

    // Legacy: si es true, la óptica se calcula como en el modelo original de MATLAB, que falla cuando
    // el sol está al norte del eje del captador (ver CalculoVectorPosicion2DEspejos). Se conserva para
    // poder comparar con las trazas de MATLAB (Factorsombra.csv, TactualFluido.csv, TactualMetal.csv).
    public static bool opticaLegacy = false;

    public static void Setup()
    {
        //  Primero inicializamos los datos del sistema del captador.
        Inicializacion();

        //  Ahora preparamos el sistema para operación.


        //--1--// Cargamos los datos experimentales

        ObtenerDatos();
        //  Aprovechamos que son variables públicas, no tenemos ni que recogerlas.


        //--2--// Interpolamos los datos de las medidas, para tener una base de muestras mayor

        numeroperiodosint = (int)Math.Ceiling(incrementodetiempo / tint);
        hora1       = Interpola(numeroperiodosint, hora1);
        caudal1     = Interpola(numeroperiodosint, caudal1);
        Tentrada1   = Interpola(numeroperiodosint, Tentrada1);
        Tsalida1    = Interpola(numeroperiodosint, Tsalida1);
        I1          = Interpola(numeroperiodosint, I1);
        Tambiente1  = Interpola(numeroperiodosint, Tambiente1);


        //--3--// Inicialización de las variables.

        mes1 = mes; // Esto mejor lo quitamos, directamente eliminamos las variables: anyo1, mes1, dia1;
                    // puesto que ya contamos con las simples, porque hemos incluido "DatosSistema" aqui.
        diajuliano1 = FresnelSupport.CalculoDiaJuliano(anyo, mes, dia);

        angulodiario1 = FresnelSupport.CalculoAnguloDiario(diajuliano1);

        minuto1 = new double[hora1.Length];
        for(i = 0; i < hora1.Length; i++)
        {
            // Rematar este cálculo en busca de los dos decimales, para que tenga sentido? // ***
            minuto1[i] = Math.Floor(Math.Abs(hora1[i] - Math.Truncate(hora1[i]))*60);
        }

        // Aplicamos, para inicializar el parametro Ts1, la funcion, al primer elemento de los datos experimentales
        Ts1 = FresnelSupport.CalculoHoraSolar(hora1[0], minuto1[0], mes, angulodiario1);

        factorsombra1 = FresnelSupport.eficienciaGeoYSombras(angulodiario1, Ts1);

        Tf = new double[numeroPartesDiscretasSistema];   // Tiene la longitud de las partes de fluido que consideramos en el sistema.
        for(i = 0; i < numeroPartesDiscretasSistema; i++)
        {
            Tf[i] = Tentrada1[0];   // Inicializar la temperatura del fluido
        }

        Tm = new double[Tf.Length];
        for(i = 0; i < numeroPartesDiscretasSistema; i++)
        {
            Tm[i] = Tf[i] + 7;    // Inicializar la temperatura del metal
        }


        //--4--// Cálculos necesarios para el funcionamiento del programa.

        //  Cálculo del número de iteraciones, correspondientes a los tiempos de
        //  simulación e integración que se han definido en el fichero de
        //  configuración. También se calcula el tiempo máximo de simulación.
        //-> tiempomax es el número máximo de iteraciones que hará el bucle principal.
        // Es así porque se corresponde con la longitud del archivo de datos (podríamos haber
        // puesto cualquier otra de las variables que contiene).
        tiempomax = Tentrada1.Length;
        
        //-> Ntotal es el número de iteraciones del bucle principal de simulación,
        // calculado en base a los tiempos que hemos indicado en Inicializacion.
        // Si es mayor que tiempomax, se sobreescribe, pues no tendríamos datos para hacer
        // la simulación. *** Revisar esto por si tiene sentido anularlo y ceñirse al número de muestras que tenemos.
        Ntotal = Math.Floor(Fresnel.tiemposimulacion / Fresnel.tint);
        if(Ntotal > tiempomax) Ntotal = tiempomax;

        // Cada cuantas muestras se actualizan las eficiencias
        //-> tactualizacion marca la frecuencia de actualización de FactorSombra, que aglutina bastantes cálculos
        // sobre la eficiencia geométrica y las sombras posibles en el captador.
        tactualizacion = Math.Ceiling(Fresnel.tacteficiencias / Fresnel.tint); // *** Revisarlo y corregir

        // Cada cuantas muestras hay que leer los datos del fichero.
        //-> Ahora mismo no lo usamos para nada. A expensas de aclarar cuál era el objetivo.
        incrtiempo = Math.Ceiling(Fresnel.incrementodetiempo / Fresnel.tint); // *** Revisarlo y corregir

        // Para representacion grafica
        // horarep = 11;   // *** eliminarlo si no sirve

        k1 = 0; // k es un parámetro que determinamos en SetUp, por si quisiéramos empezar en una muestra determinada.
                // De todas formas, para realizar eso con éxito, deberíamos parametrizarlo de manera que el tiempo fuese acorde.

        Debug.Log("Fresnel se ha cargado");
    }

    private static void Inicializacion()
    {
        Debug.Log("Los datos del sistema se han cargado");
        
        // Introducir fecha correspondiente a los datos que se usaran para la simulacion
        // En realidad estos datos tenemos que cargarlos de un fichero, estas declaraciones no me sirven
        anyo  = 2009;   //  System.DateTime.Now.Year;
        mes   = 06;     //  System.DateTime.Now.Month;
        dia   = 29;     //  System.DateTime.Now.Day;
        // hora  = System.DateTime.Now.TimeOfDay.Hours;
        // minuto = System.DateTime.Now.TimeOfDay.Minutes;

        // Tiempo de integración
        dt      = 0.5;
        reext   = 0.0225;

        // ------------------->>PARTE CONFIGURABLE DEL FICHERO>>--------------------
        //__________________________________________________________________________
        // Tiempo de integración, Tiempo de muestreo de sensores, Simulación,
        // ---------------------Representación en segundos--------------------------
        // Tiempo de integración
        tint = 0.25;

        // Tiempo de muestreo de sensores. 
        // Si se dan cada 15 minutos son 900 segundos.
        incrementodetiempo = 60; 

        // Tiempo de simulación en segundos
        tiemposimulacion = 7*3600; 
        tiempoderepresentacion = 10; //cada minuto

        // El tiempo para actualizar las eficiencias en segundos.
        tacteficiencias = 10; 

        // hora de comienzo en decimal
        // *** pendiente de corregir, creo que no queremos indicar una hora de comienzo de las medidas, simplemente
        //    tomaremos la del fichero
        horacomienzo = 11; // A ver esto de donde sale

        // Asignacion de valor de variables dimensionales

        // Tuberia 1 [m]
        diametrointeriortubo = 0.068; //[m]
        diametroexteriortubo = 0.071; //[m]

        // Tuberia 2 [m]
        diametrointeriortubo2 = 0.076986659489532;    //[m]
        diametroexteriortubo2 = 0.16;                 //[m]

        // Apertura del colector [m]
        G = 0.5*11; 

        // Características del metal DIN 1.4404
        pm = 8027;    //Densidad del metal (DIN 1.4404) [kg/m3]
        Cm = 500;     //Calor específico del metal      [J/kg°C] 

        // MODELO ÓPTICO DEL CAPTADOR SOLAR FRESNEL
        //__________________________________________________________________________
        //  Variables de orientación y posición:Latitud y longitud 
        //  y orientacion e inclinación del campo

        Longitud    = -6;
        Latitud     = 37.41;
        // Ojo: en C# 3/600 y 11/3600 son divisiones enteras y valen 0, así que antes oriplanta
        // quedaba en 12º exactos. Se usan literales double para evaluar la misma expresión que
        // el modelo original en MATLAB (12.0081º). Con este valor el factor de sombra coincide
        // con Factorsombra.csv en todos los pasos; con 12º exactos difiere en el 38 % de ellos.
        oriplanta   = (12 + 3.0/600 + 11.0/3600)*Math.PI/180;
            // ¿Que sentido tiene esta transformacion?
            // Entiendo que se debe a que la planta tiene desviacion de 
            // 12º 3' 1'' de la direccion sur (pero entonces no entiendo el '11' en la formula, ni el 600 dividiendo)

        // Dimensiones y propiedades del tubo receptor.
        //__________________________________________________________________________
        //   Definición de reflectividad y factores de eficiencia.
        //   Se ha supuesto que si está limpio factorensuciamiento1=0.9 
        //   y factorensuciamiento2=0.9, y si está sucio 0.8 para ambos.
        Absortancia     = 0.94f;
        Transmisividad  = 0.96f;
        Reflectividad   = 0.9f*0.9f;

        Reflectividadsecundaria = 0.77f;
        factorensuciamiento1    = 0.8f;
        factorensuciamiento2    = 0.8f;

        // -------->>AQUÍ COMIENZA LA PARTE NO CONFIGURABLE DEL FICHERO<<----------
        //                          CÁLCULOS INICIALES.
        //__________________________________________________________________________

        // recoger las eficiencias de ficheros
        Eficienciamedia = Absortancia*Reflectividad*Transmisividad*Reflectividadsecundaria
                            *factorensuciamiento1*factorensuciamiento2;
        // Para Tuberia 1
        // Diametro propio de la tuberia [m]        
        L = Math.PI*diametrointeriortubo; 

        // Areas transversales del fluido[m2]
        Af = Math.PI*Math.Pow(diametrointeriortubo, 2)/4; 
        Am = Math.PI*(Math.Pow(diametroexteriortubo, 2) - Math.Pow(diametrointeriortubo, 2))/4;

        // Para Tuberia 2
        // Diametro propio de la tuberia 2[m]
        L2 = Math.PI*diametrointeriortubo2; 

        // Areas transversales del fluido [m2]
        Af2 = Math.PI*Math.Pow(diametrointeriortubo2, 2)/4;
        Am2 = Math.PI*(Math.Pow(diametroexteriortubo2, 2) - Math.Pow(diametrointeriortubo2, 2))/4;//(m2)
    }

    private static void ObtenerDatos()
    {
        string ruta = rutaDatosMedidos ?? Path.Combine(Application.dataPath, "DataFiles", "datosMedidos.csv");
        string[,] DatosCSV = CSVReader.LeerCSV(ruta);

        if(DatosCSV.GetLength(0) < 2 || DatosCSV.GetLength(1) < 7)
            throw new InvalidDataException("El fichero de medidas debe tener al menos 2 filas y 7 columnas: " + ruta);

        int longitudBucle = DatosCSV.GetLength(0);
        int errores = 0;

        hora1      = new double[DatosCSV.GetLength(0)];
        caudal1    = new double[DatosCSV.GetLength(0)];
        Tentrada1  = new double[DatosCSV.GetLength(0)];
        Tsalida1   = new double[DatosCSV.GetLength(0)];
        I1         = new double[DatosCSV.GetLength(0)];
        Tambiente1 = new double[DatosCSV.GetLength(0)];

        for(int contador = 0; contador < longitudBucle; contador++)
        {
            errores += LeerNumero(DatosCSV, contador, 0, "hora",        out hora1[contador]);      // h (decimal)
            errores += LeerNumero(DatosCSV, contador, 1, "caudal",      out caudal1[contador]);    // m3/h
            errores += LeerNumero(DatosCSV, contador, 2, "Tª entrada",  out Tentrada1[contador]);  // ºC
            errores += LeerNumero(DatosCSV, contador, 3, "Tª salida",   out Tsalida1[contador]);   // ºC
            errores += LeerNumero(DatosCSV, contador, 5, "irradiancia", out I1[contador]);         // W/m2
            errores += LeerNumero(DatosCSV, contador, 6, "Tª ambiente", out Tambiente1[contador]); // ºC
        }
        if(errores > 0)
            Debug.LogError("Datos de medidas: " + errores + " valores no se pudieron convertir a número (se han tomado como 0) en " + ruta);
    }

    private static int LeerNumero(string[,] datos, int fila, int columna, string nombre, out double valor)
    {
        // Los ficheros usan siempre punto decimal: se lee con la cultura invariante. Con la cultura
        // del sistema, en un equipo configurado en español "12.9375" se leería como 129375.
        if(Double.TryParse(datos[fila, columna], NumberStyles.Float, CultureInfo.InvariantCulture, out valor))
            return 0;
        if(fila < 5) Debug.LogWarning("Error al convertir " + nombre + " a formato double, en el indice: " + fila);
        return 1;
    }

    private static double[] Interpola(int numeroMuestras, double[] datosOrigen)
    {
        // Interpolación lineal: cada intervalo entre dos medidas se divide en numeroMuestras pasos
        // de integración, empezando en la propia medida, y se añade la última medida al final.
        // La versión anterior generaba numeroMuestras-1 puntos por intervalo y omitía las medidas
        // originales, de modo que los datos avanzaban 240/239 veces más rápido que el reloj solar
        // de la simulación (unos 1.75 min de desfase al cabo de 7 h).
        int tam = datosOrigen.Length - 1;
        double[] vectorsalida = new double[tam * numeroMuestras + 1];

        int n = 0;
        for(int i = 0; i < tam; i++)
        {
            double incremento = (datosOrigen[i + 1] - datosOrigen[i]) / numeroMuestras;
            for(int j = 0; j < numeroMuestras; j++)
            {
                vectorsalida[n++] = datosOrigen[i] + incremento * j;
            }
        }
        vectorsalida[n] = datosOrigen[tam];

        return vectorsalida;
    }

}