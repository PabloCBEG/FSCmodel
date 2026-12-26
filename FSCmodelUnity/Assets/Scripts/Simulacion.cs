using System;
using System.Globalization;
using System.IO;
using UnityEngine;

public class Simulacion : MonoBehaviour
{
    // Nombre del fichero donde se guarda, en cada paso, la temperatura del fluido a la salida del
    // captador. En el editor se escribe en Assets/Scripts, como hasta ahora; en una
    // build, en Application.persistentDataPath. Una ruta absoluta se usa tal cual.
    [SerializeField]
    [Tooltip("Fichero de salida con la temperatura del fluido a la salida del captador en cada paso")]
    string outputFileName = "Prueba1.txt";

    [SerializeField]
    [Tooltip("Usa la óptica del modelo original de MATLAB, sin la corrección para el sol al norte del eje")]
    bool opticaLegacy = false;


    // Temperatura de salida del captador a partir de la cual se desenfoca (Porcentajetubo = 0).
    const double TemperaturaMaximaSalida = 180;

    double[] TemperaturaFluidoSimulacion, TemperaturaMetalSimulacion;
    double   IrradianciaSimulacion, PorcentajeTuboSimulacion, TiempoSolarSimulacion, FactorSombraSimulacion,
             TemperaturaAmbienteSimulacion, qSimulacion, EficienciaMediaSimulacion,
             minutoSimulacion, horaSimulacion;
    int j, Ntotal, tactualizacion, indiceSalidaCaptador;
    double incrementoMinutos;
    bool terminada;

    StreamWriter salida;

    void Awake()
    {
        Debug.Log("Simulacion ha empezado");

        // Modifica el tiempo fijado de repetición del bucle. Para que tuviera sentido del todo,
        // habría que ejecutar los cálculos cada 10 iteraciones del bucle (así, el tiempo de
        // muestreo es realmente 0.25 s, como es en el modelo en matlab). De todas formas, los
        // resultados son aceptables sin llevar a cabo esta corrección sugerida.
        Time.fixedDeltaTime = 0.025f;

        try
        {
            // Se pone en marcha el sistema:
            Fresnel.opticaLegacy = opticaLegacy;
            Fresnel.Setup();
        }
        catch(Exception e)
        {
            Debug.LogError("No se pudo inicializar el modelo Fresnel: " + e.Message);
            terminada = true;
            enabled = false;
            return;
        }

        // Los vectores de estado son los de Fresnel: se actualizan en el sitio en cada paso.
        TemperaturaFluidoSimulacion = Fresnel.Tf;
        TemperaturaMetalSimulacion  = Fresnel.Tm;

        // A hora y minuto de la simulación se les dan los valores del primer elemento de las muestras,
        // porque a partir del primer paso, el mismo bucle de simulación las calculará.
        // hora1 está en horas decimales: se separa la parte entera para no contar los minutos dos
        // veces al calcular la hora solar (hora + minuto/60).
        // Atencion al espíritu o la intención de la declaración en el modelo original: no es lo que estamos
        // haciendo: (original:) x = find(abs(hora-horacomienzo)==min(abs(hora-horacomienzo))); hora = hora(x);
        horaSimulacion              = Math.Floor(Fresnel.hora1[Fresnel.k1]);
        minutoSimulacion            = Fresnel.minuto1[Fresnel.k1];

        EficienciaMediaSimulacion = Fresnel.Eficienciamedia;
        // k1 es un parámetro que determinamos en SetUp, por si quisiéramos empezar en una muestra determinada.
        j = Fresnel.k1;

        // Salida del captador: último trozo del tubo absorbedor. Es el Tf(64) del modelo de MATLAB
        // (índices desde 1); antes se usaba Tf[64], que en C# es el primer trozo de tubería.
        indiceSalidaCaptador = Fresnel.numeroPartesDiscretasTuboCaptador - 1;

        Ntotal = (int)Fresnel.Ntotal;
        tactualizacion = (int)Fresnel.tactualizacion;
        // Minutos que avanza el reloj solar entre dos actualizaciones de las eficiencias.
        incrementoMinutos = tactualizacion * Fresnel.tint / 60;

        AbrirSalida();
    }

    void AbrirSalida()
    {
        string ruta = outputFileName;
        if(!Path.IsPathRooted(ruta))
        {
#if UNITY_EDITOR
            ruta = Path.Combine(Application.dataPath, "Scripts", ruta);
#else
            ruta = Path.Combine(Application.persistentDataPath, ruta);
#endif
        }
        try
        {
            // Se abre una sola vez y se sobrescribe en cada ejecución. Antes se abría y cerraba el
            // fichero en cada paso (File.AppendAllText) y los resultados de varias ejecuciones se
            // acumulaban en el mismo fichero.
            salida = new StreamWriter(ruta, false);
            Debug.Log("Resultados en: " + ruta);
        }
        catch(Exception e)
        {
            Debug.LogError("No se pudo abrir el fichero de salida '" + ruta + "': " + e.Message);
            salida = null;
        }
    }

    void FixedUpdate()
    {
        if(terminada) return;

        if(j >= Ntotal)
        {
            // Los vectores de datos tienen Ntotal muestras (índices 0..Ntotal-1). Antes se
            // comprobaba j > Ntotal, se leía la muestra Ntotal y se lanzaba IndexOutOfRangeException
            // en cada paso sin llegar a detener la simulación.
            Terminar();
            return;
        }

        TemperaturaFluidoSimulacion[0]  = Fresnel.Tentrada1[j]; //  Inicializamos el primer valor (la temperatura de entrada del fluido)
        IrradianciaSimulacion           = Fresnel.I1[j];        //  Es constante para todo el sistema
        TemperaturaAmbienteSimulacion   = Fresnel.Tambiente1[j];//  Es constante para todo el sistema
        qSimulacion                     = Fresnel.caudal1[j];   //  Es constante para toda la tubería

        PorcentajeTuboSimulacion = 1;
        // Si la temperatura de salida es mayor que 180ºC
        if(TemperaturaFluidoSimulacion[indiceSalidaCaptador] > TemperaturaMaximaSalida) PorcentajeTuboSimulacion = 0;

        if(qSimulacion < 0) qSimulacion = 0;

        if(j % tactualizacion == 0)
        {
            // Primero se evalúan las eficiencias a la hora actual y después se avanza el reloj,
            // como en el modelo de MATLAB. Antes se avanzaba antes de calcular, así que el factor
            // de sombra iba 10 s adelantado (con este orden coincide con Factorsombra.csv).
            TiempoSolarSimulacion = FresnelSupport.CalculoHoraSolar(horaSimulacion, minutoSimulacion, Fresnel.mes1, Fresnel.angulodiario1);

            FactorSombraSimulacion = FresnelSupport.eficienciaGeoYSombras(Fresnel.angulodiario1, TiempoSolarSimulacion);

            minutoSimulacion += incrementoMinutos;
            if(minutoSimulacion >= 60)
            {
                horaSimulacion++;
                if(horaSimulacion >= 24) horaSimulacion -= 24;
                minutoSimulacion -= 60;
            }
        }

        FresnelSupport.CalculoTemperaturaEnSitio(   TemperaturaMetalSimulacion,
                                                    TemperaturaFluidoSimulacion,
                                                    TemperaturaAmbienteSimulacion,
                                                    IrradianciaSimulacion,
                                                    FactorSombraSimulacion,
                                                    qSimulacion,
                                                    EficienciaMediaSimulacion,
                                                    PorcentajeTuboSimulacion);

        // Store data for later plotting
        if(salida != null)
            salida.WriteLine(TemperaturaFluidoSimulacion[indiceSalidaCaptador].ToString("R", CultureInfo.InvariantCulture));

        j++;
    }

    void Terminar()
    {
        terminada = true;
        CerrarSalida();
        Debug.Log("Simulacion terminada tras " + j + " pasos");
#if UNITY_EDITOR
        UnityEditor.EditorApplication.isPlaying = false;
#else
        Application.Quit();
#endif
    }

    void CerrarSalida()
    {
        if(salida == null) return;
        salida.Dispose();
        salida = null;
    }

    // Si se detiene la simulación antes de terminar, el fichero se cierra igualmente.
    void OnDestroy()
    {
        CerrarSalida();
    }
}
