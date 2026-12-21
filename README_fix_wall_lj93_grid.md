# fix wall/lj93/grid

Flache 9-3-Wand mit lateral variierender Benetzbarkeit. Das Feld kommt als
Textdatei aus DropletRelaxer (`<run>.substrate.dat`, Format 1):
δκ(x, y) = cos θ(x, y) − κ₀ an den Knoten eines Rechteckgitters, dazwischen
bilinear. LAMMPS und DropletRelaxer arbeiten damit auf exakt demselben Feld
(getestet: Abweichung ~1e-13).

## Syntax

```
fix ID group-ID wall/lj93/grid zw epsilon sigma cutoff mapfile keyword value ...
```

| Argument | Bedeutung |
|---|---|
| `zw` | Wandposition in z, Zahl oder `v_name` (equal-style Variable) |
| `epsilon sigma cutoff` | wie bei `fix wall/lj93` |
| `mapfile` | DropletRelaxer-Substratkarte (`*.substrate.dat`) |
| `map linear a0 a1` | Wandstärke a = a0 + a1·κ mit κ = κ₀ + δκ (Pflicht, oder:) |
| `map table file` | Tabelle mit Zeilen `κ a`, κ streng steigend, linear interpoliert, außerhalb konstant |
| `mode attract` (Default) | U = ε [R(h) − a·A(h)]: nur der attraktive Term wird skaliert (Variante A) |
| `mode scale` | U = a·ε [R(h) − A(h)]: das ganze Potential wird skaliert (Variante B) |
| `side lo` (Default) / `hi` | Wand unterhalb (h = z − zw) oder oberhalb (h = zw − z) der Atome |
| `shift sx sy` | Gitterkoordinate = LAMMPS-Koordinate − Shift (Default 0 0) |

mit R(h) = 2/15 [(σ/h)⁹ − (σ/r_c)⁹] und A(h) = (σ/h)³ − (σ/r_c)³.
Mit a ≡ 1 sind beide Modi identisch mit `fix wall/lj93` (getestet).

Ausgaben: Skalar = Wandenergie (mit `fix_modify ID energy yes` in `pe`),
Vektor = Kraft auf die Wand (F_x, F_y, F_z) und Zahl der Atome im Cutoff.

Beispiel (Stripe-Karte aus DropletRelaxer, lineare Kalibrierung):

```
fix wall liquid wall/lj93/grid 0.0 1.0 1.0 2.5 strip.substrate.dat map linear 1.0 0.8 mode attract
fix_modify wall energy yes
thermo_style custom step temp pe f_wall[1] f_wall[2] f_wall[3] f_wall[4]
```

## Kräfte

Die Kräfte sind der exakte negative Gradient des Potentials mit dem bilinearen
Feld:

- F_z = −∂U/∂h (wie bei `fix wall/lj93`, aber mit lokalem a),
- F_x,y = −∂U/∂a · da/dκ · ∂δκ/∂x,y. Es gibt also seitliche Kräfte überall,
  wo sich das Feld ändert. Sie fallen wie A(h) ∝ h⁻³ mit dem Wandabstand ab.

Die lateralen Kräfte springen an den Zellkanten (die Energie nicht). In NVE
war die Energiedrift trotzdem gleich groß wie mit `fix wall/lj93`.

## Periodizität und Rand

`periodic 1` in der Datei: das Feld wird mit der Periode (N−1)·Δ fortgesetzt.
Sonst wird es jenseits des Gitters konstant gehalten (Gradient 0), wie in
DropletRelaxer. Stimmt die Periode nicht mit der Boxlänge überein, gibt es eine
Warnung.

## Grenzen

- Virial: nur der Normalanteil (wie `fix wall/lj93`); der Beitrag der
  lateralen Kräfte fehlt. Für NVT/NVE egal, für Druck in x/y oder NPT nicht.
- Kein `run_style respa`.
- Glatte Wand: auf homogenen Bereichen gibt es keine Wandreibung. Dissipation
  nur über das Thermostat; das Thermostat nicht an die Strömungsrichtung koppeln.

## Einbau in LAMMPS

Die beiden Dateien nach `lammps/src/` kopieren und LAMMPS normal bauen (make
oder CMake). Im Apptainer-Def-File, nach dem Klonen von LAMMPS und vor `make`:

```
git clone --depth 1 https://github.com/Holschuh/LAMMPS-files /opt/lammps-files
cp /opt/lammps-files/fix_*.h /opt/lammps-files/fix_*.cpp $LAMMPS_DIR/lammps/src/
```

Getestet mit LAMMPS stable (Version 20260930), serial und MPI.

## Tests

```
python tests/test_fix_wall_lj93_grid.py      # braucht das lammps-Python-Modul
python tests/make_test_map.py && lmp -in tests/in.film -var grid 1
```

1. a ≡ 1 gleich `fix wall/lj93` (Energie und Kräfte, beide Modi),
2. Kräfte gegen finite Differenzen der Energie (beide Modi, Tabelle, side hi),
3. Feld an 300 Punkten gleich der bilinearen Referenz und gleich
   DropletRelaxer (`MapField.delta_kappa`), auch mit `shift` über die Periode,
4. Wandkraft gleich minus Summe der Atomkräfte,
5. `in.film`: NVE-Drift und Laufzeit gegen `fix wall/lj93`, 1 gegen 4 MPI-Ranks.
