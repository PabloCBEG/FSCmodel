// Escala de temperatura: luminosidad siempre decreciente (frío = claro, caliente = oscuro).
const PARADAS = [[255, 226, 140], [252, 176, 66], [238, 108, 44], [190, 38, 58], [92, 16, 66]];

export function colorTemperatura(t, min, max, salida = [0, 0, 0]) {
  const u = Math.max(0, Math.min(1, (t - min) / (max - min || 1))) * (PARADAS.length - 1);
  const i = Math.min(PARADAS.length - 2, Math.floor(u)), f = u - i;
  for (let c = 0; c < 3; c++) salida[c] = PARADAS[i][c] + (PARADAS[i + 1][c] - PARADAS[i][c]) * f;
  return salida;
}
export const degradadoCSS = `linear-gradient(90deg, ${PARADAS.map(c => `rgb(${c})`).join(', ')})`;
