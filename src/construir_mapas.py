"""Builds the recombination maps used by SLiM from the deCODE maps.

Input: mapas/fuentes/decode_palsson2024/maps.{mat,pat}.tsv (download with mapas/fuentes/descargar_fuentes.sh).
These are the maps of Palsson et al. 2025 (Nature 639: 700-707, "Complete human recombination maps"); only the cMperMb column is used, which
the file header describes as "crossover recombination maps - Halldorsson:2019" (Science 363: eaau1043). The
`map` column is the non-crossover map (NCO/Mb), not crossover recombination, and is NOT used.
Coordinates: according to the header, the `pos` column is "GRCh38 position of center of window"; 1 Mb windows.

Outputs (reproduce exactly those of 08/11/2026):
  mapas/autosomas/chr{1..22}.tsv       start, end (bp, inclusive), maternal, paternal and sex-averaged cM/Mb
  mapas/autosomas/longitudes.tsv       simulated (bp) and genetic (cM, sex-averaged) length of each autosome
  mapas/chr1_decode2019_promedio_sexos.tsv   same as autosomas/chr1.tsv (the one used by the chromosome 1 scenarios)

Window: [pos - 500 kb, pos + 500 kb). Each autosome is simulated from 0 to L = last position + 500 kb, except chromosome 1,
which is cut at 248.5 Mb (length used since the pilot). Hence the simulated lengths are not those of GRCh38 (e.g.,
chromosome 1: 248.5 Mb versus 248.96 Mb); at most the last partial window of each chromosome is lost.
Usage: python src/construir_mapas.py [OUTPUT_DIR]   (default: mapas/)
"""
import os, sys

R = os.path.dirname(os.path.abspath(__file__)) + '/..'
F = f'{R}/mapas/fuentes/decode_palsson2024'
OUT = sys.argv[1] if len(sys.argv) > 1 else f'{R}/mapas'


def lee(f):
    d = {}
    for l in open(f):
        if l.startswith('#') or l.startswith('Chr'): continue
        c = l.split('\t'); d.setdefault(c[0], {})[int(c[1])] = float(c[3])  # column 4 = cMperMb
    return d


m, p = lee(f'{F}/maps.mat.tsv'), lee(f'{F}/maps.pat.tsv')
os.makedirs(f'{OUT}/autosomas', exist_ok=True)
tot = 0; filas = []
for k in range(1, 23):
    ch = f'chr{k}'; pos = sorted(m[ch]); L = pos[-1] + 500_000
    if k == 1: L = 248_500_000
    rows = []
    for x in pos:
        ini, fin = x - 500_000, min(x + 500_000, L) - 1
        if ini >= L: break
        rows.append((ini, fin, m[ch][x], p[ch][x], (m[ch][x] + p[ch][x]) / 2))
    for dest in [f'{OUT}/autosomas/{ch}.tsv'] + ([f'{OUT}/chr1_decode2019_promedio_sexos.tsv'] if k == 1 else []):
        with open(dest, 'w', newline='\n') as f:
            f.write('inicio\tfin\tcM_Mb_materno\tcM_Mb_paterno\tcM_Mb_promedio\n')
            for r in rows: f.write('%d\t%d\t%.6f\t%.6f\t%.6f\n' % r)
    cm = sum(r[4] * (r[1] - r[0] + 1) / 1e6 for r in rows); tot += cm
    filas.append((ch, L, cm)); print(f'{ch}\t{L / 1e6:.1f} Mb\t{cm:.1f} cM')
with open(f'{OUT}/autosomas/longitudes.tsv', 'w', newline='\n') as f:
    f.write('cromosoma\tlongitud_pb\tlongitud_cM\n')
    for r in filas: f.write('%s\t%d\t%.2f\n' % r)
print(f'total: {sum(r[1] for r in filas) / 1e9:.2f} Gb, {tot:.0f} cM')
