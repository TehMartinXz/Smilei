# vega3 — Simulaciones PIC de la fuente del EMP en VEGA-3

Nota: Todos los archivos específicos del proyecto de VEGA-3 están en la carpeta vega3, el resto son archivos por defecto de Smilei.

Simulaciones de la interacción del láser VEGA-3 (CLPU) con un blanco de aluminio de 7 µm,
para estudiar la fuente del pulso electromagnético (EMP) medido en el experimento.

El flujo tiene tres pasos, uno por escala de tiempo física:

```
contraste medido ──► MULTI-fs (hidro 1D) ──► Smilei (PIC 2D)
  intensidad del       preplasma formado        pulso principal: electrones calientes,
  prepulso             antes del pico           vaina, carga que sale del blanco
```

Básicamente, hay que modelar la intensidad (mediante la curva de contraste) para que MULTI-fs pueda simular el preplasma hasta ~0.5ps antes del peak de intensidad, tiempo en el cual se pasa a Smilei para modelar (en 2D) el pulso principal y sus efectos.

Un cuarto paso corre un **estudio de sensibilidad**: cuánto cambian los resultados cuando se
varían, uno a la vez, los datos de entrada que no vienen del experimento (polarización,
intensidad, preplasma, ancho del blanco...).

> Todos los comandos se ejecutan **desde la raíz del repositorio de Smilei** (la carpeta que contiene `vega3/` - La principal de este repositorio).

---

## Carpetas

| carpeta | contenido |
|---|---|
| `data/contrast/` | curva de contraste de VEGA-3 digitalizada (Ospina-Bohórquez et al., arXiv:2311.04187, Fig. 2) |
| `data/multifs/<caso>/` | `fort.12`: parámetros de entrada de cada caso de MULTI-fs |
| `multi-fs/` | código de MULTI-fs (modificado para leer un pulso tabulado), tablas del material y ejecutable |
| `namelists/` | archivos de entrada de Smilei |
| `executables/` | scripts que corren cada paso |
| `plots/` | figuras generadas por los scripts |
| `results/` | todas las salidas de las simulaciones (**no está en git**: se genera al correr los scripts) |

## Archivos principales

| archivo | qué hace |
|---|---|
| `executables/pre-pulse-profile.py` | construye la intensidad del prepulso vs tiempo a partir del contraste → `results/contrast/` |
| `executables/multifs.sh` | corre un caso de MULTI-fs y extrae el preplasma para Smilei → `results/results-multifs/<caso>/` |
| `executables/namelist.sh` | corre cualquier namelist de `namelists/` → `results/results-smilei/<nombre>/` |
| `executables/sensitivity.sh` | corre el estudio de sensibilidad completo, sin supervisión, y escribe un informe → `results/sensibility/` |
| `namelists/vega3_tnsa_2d.py` | montaje de Smilei con y sin preplasma (modos `smoke`, `test`, `production`) |
| `namelists/vega3_sensitivity.py` | montaje de Smilei para el estudio de sensibilidad (base = montaje convergido de Emil) |
| `namelists/tst_quick_1d.py` | benchmark de Smilei, solo para comprobar la instalación |

`prepare-pulse.py`, `read-multifs.py`, `sensitivity-metrics.py` y `sensitivity-compare.py`
son auxiliares que llaman los scripts `.sh`. Cada script muestra sus opciones con `-h`, y
cada namelist lista sus opciones en su encabezado.

Casos de MULTI-fs (`data/multifs/`): `fine-grid` es el que usa Smilei; `fast-test` comprueba
que todo funcione; `extra-fine-grid`, `varnom01` y `full` son pruebas de convergencia
(malla más fina, paso de tiempo más chico, inicio en -200 ps en vez de -50 ps).

---

## Instalación (Ubuntu o WSL)

```bash
# 1. Dependencias
sudo apt update
sudo apt install -y build-essential git python3-dev python3-pip gfortran \
     libopenmpi-dev openmpi-bin libhdf5-openmpi-dev
pip3 install --user numpy h5py matplotlib        # agregar --break-system-packages si pip se niega

# 2. Smilei (desde la raíz del repositorio; 15-30 min)
export HDF5_ROOT_DIR=/usr/lib/x86_64-linux-gnu/hdf5/openmpi
make -j 8                      # en un servidor: make -j 20 machine=host_gnu (optimizado para su CPU)
make happi                     # librería de Python para el postproceso

# 3. MULTI-fs
gfortran -O2 -std=legacy vega3/multi-fs/multifs_modified.f -o vega3/multi-fs/multifs
chmod +x vega3/executables/*.sh

# 4. Prueba
vega3/executables/namelist.sh tst_quick_1d -n 2      # debe terminar con "Finished"
```

Al compilar MULTI-fs aparecen avisos como `Rank mismatch in argument`: son normales.

---

## Uso

```bash
# 1. Perfil del prepulso (segundos)
python3 vega3/executables/pre-pulse-profile.py

# 2. Preplasma con MULTI-fs
vega3/executables/multifs.sh fast-test     # ~5 min, prueba
vega3/executables/multifs.sh fine-grid     # ~30-45 min, el que usa Smilei

# 3. Smilei, sin y con preplasma
vega3/executables/namelist.sh vega3_tnsa_2d
vega3/executables/namelist.sh vega3_tnsa_2d -o "PREPLASMA='fine-grid'" -s preplasma

# 4. Estudio de sensibilidad (~8 h con 14 núcleos; necesita el paso 2 para su corrida con preplasma)
nohup vega3/executables/sensitivity.sh > /dev/null 2>&1 &
```

Resultados del estudio de sensibilidad: leer primero `results/sensibility/REPORT.txt` y luego
`plots/sensitivity.png`. Progreso: `tail -f vega3/results/sensibility/sensitivity.log`.

### Opciones y consejos

- **Opciones del namelist** van en `-o`, por ejemplo `-o "A0=7.8; POL='s'"`; `-s` agrega un
  sufijo a la carpeta de resultados. Sin `-f`, una carpeta de resultados existente nunca se sobrescribe.
- **Número de procesos**: por defecto, uno por núcleo físico. Se fija con `-n` (o con `NP=...`
  para `sensitivity.sh`). Los hilos de hyperthreading no ayudan.
- **Servidores de dos procesadores**: dos corridas pueden compartir la máquina, una por procesador:
  `SOCKET=0 vega3/executables/namelist.sh ... &` y `SOCKET=1 ...`.
- **Corridas largas**: lanzarlas con `nohup ... &` (o dentro de `tmux`) para que sobrevivan
  al cierre de la terminal, y evitar que el computador se suspenda.
- **Estudio de sensibilidad interrumpido**: volver a lanzar el mismo comando; las corridas
  terminadas se saltan.

---

## Referencias

- Smilei: J. Derouillat et al., *Comput. Phys. Commun.* **222**, 351 (2018).
- MULTI-fs: R. Ramis et al., *Comput. Phys. Commun.* **183**, 637 (2012).
- Curva de contraste: V. Ospina-Bohórquez et al., arXiv:2311.04187 (2023).
- Energía en la mancha focal: M. Ehret et al., *Photonics* **11**, 459 (2024).