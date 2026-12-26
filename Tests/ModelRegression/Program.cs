// Prueba de regresión del modelo térmico del captador Fresnel.
//
// Ejecuta Simulacion (Awake + FixedUpdate) sin Unity sobre Assets/DataFiles/datosMedidos.csv y
// compara con las trazas que generó el modelo original de MATLAB:
//   - Factorsombra.csv  : factor de sombra en cada paso (redondeado a 4 decimales)
//   - TactualFluido.csv : temperatura del fluido a la salida del captador (fila 0 = estado inicial)
//   - TactualMetal.csv  : 254 filas con el vector inicial del metal y después la traza del metal
//                         a la salida del captador
// Esa comparación se hace con la óptica legacy (Fresnel.opticaLegacy), que es la de MATLAB. La óptica
// corregida, que es la que se usa por defecto, se compara con ella y con la salida medida en la planta.
// También comprueba que la simulación termina limpiamente, que no aparecen NaN y que el resultado
// no depende de la configuración regional del sistema.
//
// Uso (desde esta carpeta):  dotnet run -c Release
using System;
using System.Collections.Generic;
using System.Diagnostics;
using System.Globalization;
using System.IO;
using System.Linq;
using System.Reflection;
using UnityEngine;

public static class Program
{
    static int fallos;

    public static int Main(string[] args)
    {
        string assets = Path.GetFullPath(args.Length > 0 ? args[0] : Path.Combine(BuscarRaiz(), "FSCmodelUnity", "Assets"));
        string datos = Path.Combine(assets, "DataFiles");
        string tmp = Path.Combine(Path.GetTempPath(), "fscmodel-regression");
        Directory.CreateDirectory(tmp);

        var r = Ejecutar(assets, Path.Combine(tmp, "salida.txt"), CultureInfo.InvariantCulture, true);
        Console.WriteLine($"Simulación: {r.Pasos} pasos en {r.Ms:F0} ms ({1000 * r.Ms / r.Pasos:F2} µs/paso), " +
                          $"{r.BytesPorPaso:F0} B reservados por paso, Ntotal = {Fresnel.Ntotal}");

        Comprobar("La simulación se detiene sola tras Ntotal pasos",
                  r.Detenida && r.Pasos == (int)Fresnel.Ntotal, $"pasos = {r.Pasos}, detenida = {r.Detenida}");
        Comprobar("Sin errores registrados", UnityEngine.Debug.Errors == 0, $"{UnityEngine.Debug.Errors} errores");
        Comprobar("Sin NaN ni infinitos en la salida", r.Salida.All(double.IsFinite), "");

        // Factor de sombra: debe coincidir con MATLAB en todos los pasos al redondear a 4 decimales.
        double[] fsRef = LeerColumna(Path.Combine(datos, "Factorsombra.csv"));
        int distintos = 0;
        for (int i = 0; i < fsRef.Length; i++)
            if (Math.Abs(Math.Round(r.FactorSombra[i], 4) - fsRef[i]) > 1e-9) distintos++;
        Comprobar("Factor de sombra igual al de MATLAB (4 decimales)", distintos == 0, $"{distintos} de {fsRef.Length} pasos distintos");

        // Temperatura del fluido a la salida del captador. MATLAB guarda el estado inicial en la fila 0.
        double[] tfRef = LeerColumna(Path.Combine(datos, "TactualFluido.csv"));
        var ef = Errores(r.Salida, tfRef.Skip(1).ToArray());
        Console.WriteLine($"  Fluido a la salida vs MATLAB: RMSE = {ef.rmse:F4} ºC, máx = {ef.max:F4} ºC");
        Comprobar("Temperatura del fluido a la salida dentro de 0.01 ºC RMSE / 0.05 ºC máx de MATLAB",
                  ef.rmse < 0.01 && ef.max < 0.05, "");

        double[] tmRef = LeerColumna(Path.Combine(datos, "TactualMetal.csv")).Skip(Fresnel.numeroPartesDiscretasSistema).ToArray();
        var em = Errores(r.MetalSalida, tmRef);
        Console.WriteLine($"  Metal a la salida vs MATLAB:  RMSE = {em.rmse:F4} ºC, máx = {em.max:F4} ºC");
        Comprobar("Temperatura del metal a la salida dentro de 0.05 ºC RMSE / 0.2 ºC máx de MATLAB",
                  em.rmse < 0.05 && em.max < 0.2, "");

        // Con una configuración regional que usa coma decimal el resultado debe ser idéntico.
        var es = Ejecutar(assets, Path.Combine(tmp, "salida-es.txt"), new CultureInfo("es-ES"), true);
        Comprobar("Resultado independiente de la configuración regional (es-ES)",
                  File.ReadAllBytes(Path.Combine(tmp, "salida.txt")).SequenceEqual(File.ReadAllBytes(Path.Combine(tmp, "salida-es.txt"))), "");

        ComprobarOpticaCorregida(r, Ejecutar(assets, Path.Combine(tmp, "salida-corregida.txt"), CultureInfo.InvariantCulture, false));

        // La API que devuelve una matriz nueva debe dar lo mismo que la versión en el sitio.
        ComprobarApiMatriz();

        Console.WriteLine(fallos == 0 ? "\nTODAS LAS COMPROBACIONES CORRECTAS" : $"\n{fallos} COMPROBACIONES FALLIDAS");
        return fallos == 0 ? 0 : 1;
    }

    class Resultado
    {
        public int Pasos; public bool Detenida; public double Ms; public double BytesPorPaso;
        public double[] Salida; public List<double> FactorSombra = new List<double>(); public List<double> MetalSalida = new List<double>();
    }

    static Resultado Ejecutar(string assets, string ficheroSalida, CultureInfo cultura, bool legacy)
    {
        var culturaPrevia = CultureInfo.CurrentCulture;
        CultureInfo.CurrentCulture = cultura;
        try
        {
            Application.dataPath = assets;
            UnityEditor.EditorApplication.isPlaying = true;
            var flags = BindingFlags.Instance | BindingFlags.NonPublic | BindingFlags.Public;
            var sim = new Simulacion();
            typeof(Simulacion).GetField("outputFileName", flags).SetValue(sim, ficheroSalida);
            typeof(Simulacion).GetField("opticaLegacy", flags).SetValue(sim, legacy);
            var awake = typeof(Simulacion).GetMethod("Awake", flags);
            var paso = (Action)Delegate.CreateDelegate(typeof(Action), sim, typeof(Simulacion).GetMethod("FixedUpdate", flags));
            var campoFs = typeof(Simulacion).GetField("FactorSombraSimulacion", flags);

            var r = new Resultado();
            awake.Invoke(sim, null);
            int nSalida = Fresnel.numeroPartesDiscretasTuboCaptador - 1;
            long bytes0 = GC.GetAllocatedBytesForCurrentThread();
            var reloj = Stopwatch.StartNew();
            while (r.Pasos < 1_000_000)
            {
                paso();
                if (!UnityEditor.EditorApplication.isPlaying) { r.Detenida = true; break; }
                r.Pasos++;
                r.FactorSombra.Add((double)campoFs.GetValue(sim));
                r.MetalSalida.Add(Fresnel.Tm[nSalida]);
            }
            r.Ms = reloj.Elapsed.TotalMilliseconds;
            r.BytesPorPaso = (GC.GetAllocatedBytesForCurrentThread() - bytes0) / (double)Math.Max(1, r.Pasos);
            r.Salida = File.ReadAllLines(ficheroSalida).Select(l => double.Parse(l, CultureInfo.InvariantCulture)).ToArray();
            return r;
        }
        finally { CultureInfo.CurrentCulture = culturaPrevia; }
    }

    static void ComprobarOpticaCorregida(Resultado legacy, Resultado corregida)
    {
        // La corrección solo puede actuar mientras el sol está al norte del eje (principio de los datos).
        var a = legacy.FactorSombra; var b = corregida.FactorSombra;
        int cruce = 0;
        for (int i = 0; i < a.Count; i++) if (a[i] != b[i]) cruce = i + 1;
        Comprobar("La óptica corregida solo cambia con el sol al norte del eje (11:00 a 11:53)",
                  cruce > 0 && cruce <= 53 * 240, $"último paso distinto: {cruce}");

        double salto = 0;
        for (int i = 1; i < b.Count; i++) salto = Math.Max(salto, Math.Abs(b[i] - b[i - 1]));
        Comprobar("El factor de sombra corregido no da saltos", salto < 0.005, $"salto máx {salto:F4}");

        double[] medida = Fresnel.Tsalida1;
        double antes = Errores(legacy.Salida, medida).rmse, ahora = Errores(corregida.Salida, medida).rmse;
        Comprobar("La óptica corregida se ajusta mejor a la salida medida", ahora < antes, $"RMSE {antes:F3} -> {ahora:F3} ºC");
    }

    static void ComprobarApiMatriz()
    {
        int n = Fresnel.numeroPartesDiscretasSistema;
        var rnd = new Random(1);
        double[] tm = Enumerable.Range(0, n).Select(_ => 60 + 100 * rnd.NextDouble()).ToArray();
        double[] tf = Enumerable.Range(0, n).Select(_ => 60 + 100 * rnd.NextDouble()).ToArray();
        double maxDif = 0;
        foreach (double caudal in new[] { 12.9, 0.3 })   // también la rama de caudal bajo
        {
            double[,] m = FresnelSupport.CalculoTemperatura(tm, tf, 30, 800, 0.9, caudal, Fresnel.Eficienciamedia, 1);
            double[] tm2 = (double[])tm.Clone(), tf2 = (double[])tf.Clone();
            FresnelSupport.CalculoTemperaturaEnSitio(tm2, tf2, 30, 800, 0.9, caudal, Fresnel.Eficienciamedia, 1);
            for (int i = 0; i < n; i++)
                maxDif = Math.Max(maxDif, Math.Max(Math.Abs(m[0, i] - tm2[i]), Math.Abs(m[1, i] - tf2[i])));
        }
        Comprobar("CalculoTemperatura (matriz) == CalculoTemperaturaEnSitio", maxDif == 0, $"diferencia máx {maxDif}");
    }

    static (double rmse, double max) Errores(IList<double> a, IList<double> b)
    {
        int n = Math.Min(a.Count, b.Count);
        double s = 0, max = 0;
        for (int i = 0; i < n; i++) { double d = a[i] - b[i]; s += d * d; max = Math.Max(max, Math.Abs(d)); }
        return (Math.Sqrt(s / n), max);
    }

    static double[] LeerColumna(string ruta) =>
        File.ReadAllLines(ruta).Where(l => l.Trim().Length > 0)
            .Select(l => double.Parse(l.Split(',')[0], CultureInfo.InvariantCulture)).ToArray();

    static void Comprobar(string nombre, bool ok, string detalle)
    {
        if (!ok) fallos++;
        Console.WriteLine($"[{(ok ? "OK" : "FALLO")}] {nombre}{(detalle.Length > 0 ? " (" + detalle + ")" : "")}");
    }

    static string BuscarRaiz()
    {
        var dir = new DirectoryInfo(AppContext.BaseDirectory);
        while (dir != null && !Directory.Exists(Path.Combine(dir.FullName, "FSCmodelUnity"))) dir = dir.Parent;
        if (dir == null) throw new DirectoryNotFoundException("No se encuentra la carpeta FSCmodelUnity");
        return dir.FullName;
    }
}
