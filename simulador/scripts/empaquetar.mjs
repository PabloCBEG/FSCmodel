// Genera dist/captador-fresnel.html: el visualizador en un solo fichero que se abre con doble clic.
// Descarga esbuild con npx la primera vez. Uso: npm run empaquetar
import fs from 'node:fs';
import { execSync } from 'node:child_process';
import { fileURLToPath } from 'node:url';
const raiz = fileURLToPath(new URL('..', import.meta.url));
fs.mkdirSync(raiz + 'dist', { recursive: true });
execSync('npx --yes esbuild@0.25.12 src/ui/app.js --bundle --minify --format=esm --charset=utf8 --alias:three=./vendor/three.module.js --outfile=dist/app.js',
  { cwd: raiz, stdio: 'inherit' });
const js = fs.readFileSync(raiz + 'dist/app.js', 'utf8').replaceAll('</script', '<\\/script');
const css = fs.readFileSync(raiz + 'css/estilo.css', 'utf8');
const html = fs.readFileSync(raiz + 'index.html', 'utf8')
  .replace(/<script type="importmap">.*?<\/script>\n/, '')
  .replace('<link rel="stylesheet" href="css/estilo.css">', () => `<style>\n${css}</style>`)
  .replace('<script type="module" src="src/ui/app.js"></script>', () => `<script type="module">\n${js}</script>`);
fs.writeFileSync(raiz + 'dist/captador-fresnel.html', html);
fs.rmSync(raiz + 'dist/app.js');
console.log(`dist/captador-fresnel.html · ${(html.length / 1024).toFixed(0)} KB`);
