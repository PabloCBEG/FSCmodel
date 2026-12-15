using UnityEngine;

public class SolarMovement : MonoBehaviour
{
    // Struct to save the position of the sun and the mirrors
    SolarMovementSupport.FresnelSystem fresnelSystem;
    float rotacionYplanta, rotacionZplanta;

    // Elevación del sol en grados (0 a 180). Se acumula aquí en lugar de leerla de
    // eulerAngles.x: a partir de 90º Unity devuelve 180 - elevación, y la corrección anterior
    // dependía de leer exactamente 90.0 (comparación de floats) y de un indicador estático
    // que no se reiniciaba entre ejecuciones.
    double elevacionSol;
    bool terminado;

    // Awake to find every mirror and the position of the sun
    void Awake()
    {
        fresnelSystem = SolarMovementSupport.FindFresnelObjects();
        Transform planta = GameObject.Find("Planta").transform;
        rotacionYplanta = planta.localRotation.eulerAngles.y;
        rotacionZplanta = planta.localRotation.eulerAngles.z;
        elevacionSol = fresnelSystem.Sun.localRotation.eulerAngles.x;
    }

    // Fixed Update to sims every instant the movement of the sun and the automatic control of every mirror
    void FixedUpdate()
    {
        if(terminado) return;

        fresnelSystem.Sun.Rotate(SolarMovementSupport.variacionMovimientoSolar, 0, 0);
        elevacionSol += SolarMovementSupport.variacionMovimientoSolar;

        // Lo hacemos por espejos, aunque para lo que estamos haciendo daría lo mismo hacerlo por filas,
        // con idea de implementarlo con más precisión en un futuro.
        for(int i = 0; i < fresnelSystem.Mirrors.GetLength(0); i++)
        {
            float anguloRotacionEspejo = (float)SolarMovementSupport.MirrorAngle(i + 1, elevacionSol);
            Quaternion rotacion = Quaternion.Euler(anguloRotacionEspejo, rotacionYplanta, rotacionZplanta);

            // Recorremos todas las filas y todas las columnas para girar los espejos
            for(int j = 0; j < fresnelSystem.Mirrors.GetLength(1); j++)
                if(fresnelSystem.Mirrors[i, j] != null)
                    fresnelSystem.Mirrors[i, j].rotation = rotacion;
        }

        // El sol se ha puesto: se detiene la simulación.
        if(elevacionSol > 180)
        {
            terminado = true;
#if UNITY_EDITOR
            UnityEditor.EditorApplication.isPlaying = false;
#else
            Application.Quit();
#endif
        }
    }
}
