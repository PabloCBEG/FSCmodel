using UnityEngine;
using System.IO;

public static class CSVReader
{
    public static string[,] LeerCSV(string filePath)
    {
        // Devuelve los valores del .csv organizados en una matriz [líneas, columnas] de strings.
        // El número de columnas es el de la primera línea; las celdas que falten en una línea
        // más corta quedan a null y las que sobren en una más larga se descartan con un aviso.

        if (!File.Exists(filePath))
        {
            //  Si no existe el archivo cuyo path nos han pasado, sacamos error por pantalla y
            // lanzamos la excepción: sin datos no se puede seguir.
            Debug.LogError("File not found: " + filePath);
            throw new FileNotFoundException("File not found: " + filePath, filePath);
        }

        // Se lee el fichero una sola vez (antes se recorría tres veces: contar líneas,
        // leer la primera y leer los datos).
        string[] lineas = File.ReadAllLines(filePath);

        // Se ignoran las líneas vacías del final (p. ej. un salto de línea final duplicado).
        int numberOfLines = lineas.Length;
        while (numberOfLines > 0 && lineas[numberOfLines - 1].Trim().Length == 0) numberOfLines--;
        if (numberOfLines == 0) return new string[0, 0];

        int numberOfColumns = lineas[0].Split(',').Length;
        string[,] valor = new string[numberOfLines, numberOfColumns];

        for (int i = 0; i < numberOfLines; i++)
        {
            string[] values = lineas[i].Split(',');     // Separamos los valores según las comas
            if (values.Length > numberOfColumns)
                Debug.LogWarning("La línea " + (i + 1) + " de " + filePath + " tiene más columnas que la primera; se ignoran las sobrantes");
            int columnas = values.Length < numberOfColumns ? values.Length : numberOfColumns;
            for (int j = 0; j < columnas; j++)
                valor[i, j] = values[j];
        }

        return valor;
    }
}
