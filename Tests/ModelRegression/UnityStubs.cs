// Sustitutos mínimos de la API de Unity que usan los scripts del modelo térmico, para poder
// ejecutarlos con dotnet fuera del editor. No forman parte del proyecto de Unity.
using System;

namespace UnityEngine
{
    public class Object {}
    public class Behaviour : Object { public bool enabled = true; }
    public class MonoBehaviour : Behaviour {}

    public static class Debug
    {
        public static int Errors;
        public static void Log(object message) {}
        public static void LogWarning(object message) { Console.WriteLine("[Warning] " + message); }
        public static void LogError(object message) { Errors++; Console.WriteLine("[Error] " + message); }
    }

    public static class Time { public static float fixedDeltaTime = 0.02f; }

    public static class Application
    {
        public static string dataPath = "";
        public static string persistentDataPath = "";
        public static void Quit() {}
    }

    [AttributeUsage(AttributeTargets.Field)] public class SerializeField : Attribute {}
    [AttributeUsage(AttributeTargets.Field)] public class TooltipAttribute : Attribute { public TooltipAttribute(string tooltip) {} }
}

namespace UnityEditor
{
    public static class EditorApplication { public static bool isPlaying = true; }
}
