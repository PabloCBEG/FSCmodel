using System;
using System.Collections.Generic;
using UnityEngine;

// Funciones de apoyo de SolarMovement. Solo tiene miembros estáticos, así que es una clase
// estática en lugar de un MonoBehaviour (no está asignada a ningún objeto de la escena).
public static class SolarMovementSupport
{
    // Parameters
    const int numberOfMirrorsInLine = 16;
    const int fresnelCollectorHeight = 4;   //metros
    public const float variacionMovimientoSolar = 0.5f;  //grados

    // Struct to save the position of the sun and the mirrors
    public struct FresnelSystem
    {
        public Transform Sun;
        public Transform[,] Mirrors;    // [fila, espejo]; la fila 0 es "Fila1"
    }

    // Function that find every mirror and the position of the sun
    public static FresnelSystem FindFresnelObjects()
    {
        FresnelSystem fresnelSystem;
        fresnelSystem.Sun = GameObject.Find("Sun").transform;
        GameObject[] aux = GameObject.FindGameObjectsWithTag("Mirror");

        // Cada espejo se asigna a la fila que indica el nombre de su padre ("Fila1" ... "FilaN").
        // Antes se agrupaban de 16 en 16 en el orden que devuelve FindGameObjectsWithTag, que Unity
        // no garantiza: un espejo podía acabar en otra fila y girar con el ángulo equivocado.
        var filas = new SortedDictionary<int, List<Transform>>();
        bool porNombre = true;
        foreach(GameObject mirror in aux)
        {
            int fila;
            Transform padre = mirror.transform.parent;
            if(padre == null || !padre.name.StartsWith("Fila") || !int.TryParse(padre.name.Substring(4), out fila))
            {
                porNombre = false;
                break;
            }
            List<Transform> lista;
            if(!filas.TryGetValue(fila, out lista)) filas[fila] = lista = new List<Transform>();
            lista.Add(mirror.transform);
        }

        if(porNombre && filas.Count > 0)
        {
            int espejosPorFila = 0;
            foreach(var lista in filas.Values) espejosPorFila = Math.Max(espejosPorFila, lista.Count);
            int numeroFilas = 0;
            foreach(int fila in filas.Keys) numeroFilas = Math.Max(numeroFilas, fila);

            fresnelSystem.Mirrors = new Transform[numeroFilas, espejosPorFila];
            foreach(var par in filas)
                for(int j = 0; j < par.Value.Count; j++)
                    fresnelSystem.Mirrors[par.Key - 1, j] = par.Value[j];
            return fresnelSystem;
        }

        // Si la jerarquía no sigue el patrón FilaN se mantiene el agrupamiento anterior.
        Debug.LogWarning("Los espejos no cuelgan de objetos 'FilaN': se agrupan en el orden de búsqueda");
        int i = 0, k = 0;
        fresnelSystem.Mirrors = new Transform[aux.Length/numberOfMirrorsInLine, numberOfMirrorsInLine];
        foreach(GameObject mirror in aux)
        {
            if(i >= fresnelSystem.Mirrors.GetLength(0)) break;
            fresnelSystem.Mirrors[i, k] = mirror.transform;
            k++;
            if(k == numberOfMirrorsInLine)
            {
                i++;
                k = 0;
            }
        }

        return fresnelSystem;
    }

    public static double MirrorAngle(int rowNumber, double anguloSol)
    {
        // La funcion recibe el numero de fila del espejo, sabiendo que empezamos a contar por el espejo que en Unity
        // se corresponde con Fila1, y la elevación del sol en grados (0 al amanecer, 90 en el cénit,
        // 180 al anochecer).
        double anguloEspejo, h, angulo1;

        int coeficiente = Math.Abs(6 - rowNumber);

        // Calculo de la longitud del vector que une el centro del espejo con el tubo colector
        h = Math.Sqrt(Math.Pow(fresnelCollectorHeight, 2) + Math.Pow(coeficiente*0.7, 2));

        // Ángulo, en grados, con el que se ve el tubo desde el espejo respecto a la vertical.
        // (Antes había una rama alternativa que comparaba el Asin en radianes con 90 y nunca se ejecutaba.)
        angulo1 = 180*Math.Asin(coeficiente*0.7 / h)/Math.PI;

        double angulo2 = 180 - 90 - angulo1;
        double angulo3 = 90 + angulo1;

        if(rowNumber > 5)   anguloEspejo = (angulo2 + anguloSol)/2;
        else                anguloEspejo = (angulo3 + anguloSol)/2;

        return -anguloEspejo;
    }

}
