#!/bin/bash
set -euo pipefail

ns_to_nsteps() {
  local NS="${1:?usage: ns_to_nsteps <ns>}"
  local DT_PS="${2:-0.002}"

  awk -v ns="$NS" -v dt="$DT_PS" 'BEGIN {
    printf "%.0f", (ns * 1000) / dt
  }'
}

ns_to_ps() {
  local NS="${1:?usage: ns_to_ps <ns>}"

  awk -v ns="$NS" 'BEGIN {
    printf "%.6f", ns * 1000.0
  }'
}

steps_to_ps() {
  local STEPS="${1:?usage: steps_to_ps <steps>}"
  local DT_PS="${2:-0.002}"

  awk -v steps="$STEPS" -v dt="$DT_PS" 'BEGIN {
    printf "%.6f", steps * dt
  }'
}

if [[ $# -lt 2 || $# -gt 5 ]]; then
  echo "Usage: $0 <input.pdb> <md_duration_ns> <target_frames> <reference.pdb> <run_mobywat>" >&2
  echo "  md_duration_ns > 0 runs MD; 0 skips it (minimize only)." >&2
  echo "  run_mobywat (default 1): 1 runs MobyWat after MD; 0 skips it (intermediate cycle)." >&2
  exit 1
fi

command -v gmx >/dev/null || { echo "Error: gmx not found" >&2; exit 1; }
command -v python3 >/dev/null || { echo "Error: python not found" >&2; exit 1; }

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/pipeline_common.sh"

INPUT_PDB="$1"
INPUT_ABS="$(cd -P "$(dirname "$INPUT_PDB")" && pwd)/$(basename "$INPUT_PDB")"
INPUT_DIR="$(dirname "$INPUT_ABS")"
PDB_NAME="$(basename "${INPUT_ABS%.pdb}")"
MD_DURATION="$2"
TARGET_FRAMES="${3:-1000}"
REFERENCE_PDB="${4:-}"
RUN_MOBYWAT="${5:-1}" # 1 = run MobyWat after MD (final cycle); 0 = skip (intermediate cycle)
DT_PS="${MWDROP_MD_DT_PS:-0.001}" # MD time step in ps (1 fs default; env-overridable for parameter studies)
MD_CUTOFF_NM="${MWDROP_MD_CUTOFF_NM:-333.3}" # MD rlist/rcoulomb/rvdw in nm (333.3 = effectively no cutoff in vacuum)
MD_TEMP_K="${MWDROP_MD_TEMP_K:-300}" # MD thermostat / initial-velocity temperature in K
# Optional MD-only solute position-restraint force constant (kJ/mol/nm^2). Unset = pdb2gmx's 1000
# in every stage (default behaviour); set = posre*.itp gets a POSRES_FC macro: 1000 for EM/CG, this value for MD.
MD_POSRES_FC="${MWDROP_MD_POSRES_FC:-}"
# Water model / force field for pdb2gmx (env-overridable for parameter studies). Force fields shipped
# in pipeline/forcefields/<name>.ff are linked into the run dir, where pdb2gmx and grompp find them.
# OPC3/OPC are not part of GROMACS' amber99sb-ildn, so they select the shipped copy amber99sb-ildn-mw.
WATER_MODEL="${MWDROP_WATER_MODEL:-tip3p}"
FORCE_FIELD="${MWDROP_FF:-amber99sb-ildn}"
if [[ "$WATER_MODEL" == opc3 || "$WATER_MODEL" == opc ]] && [[ "$FORCE_FIELD" == amber99sb-ildn ]]; then
  FORCE_FIELD="amber99sb-ildn-mw"
fi
# Final-iteration MD replicas: N independent runs from the same minimized structure (replica 1 = the
# usual run with MD_SEED, replica R uses MD_SEED+R-1), run concurrently on nproc/N threads each and
# concatenated for MobyWat. 1 = a single MD run (old behaviour). Intermediate MD always runs once.
MD_REPLICAS="${MWDROP_MD_REPLICAS:-1}"
MD_SEED="${MWDROP_MD_SEED:-28480426}"
[[ "$MD_REPLICAS" =~ ^[1-9][0-9]*$ ]] || { echo "Error: MWDROP_MD_REPLICAS must be a positive integer" >&2; exit 1; }
# trjconv -fit mode for the MobyWat trajectory (progressive | rot+trans)
FIT_MODE="${MWDROP_FIT_MODE:-progressive}"
if [[ -n "$MD_POSRES_FC" ]]; then
  EM_POSRES_DEFINE=" -DPOSRES_FC=1000"
  MD_POSRES_DEFINE=" -DPOSRES_FC=${MD_POSRES_FC}"
else
  EM_POSRES_DEFINE=""
  MD_POSRES_DEFINE=""
fi

# Setup logging in the INPUT_DIR (output directory)
LOGFILE="${INPUT_DIR}/application.LOG"
setup_logging "$LOGFILE"

log "Starting gromacs.sh (GROMACS mode)"
log "INPUT_PDB=$INPUT_PDB"
log "INPUT_ABS=$INPUT_ABS"
log "INPUT_DIR=$INPUT_DIR"
log "MD_DURATION=$MD_DURATION ns"
log "TARGET_FRAMES=$TARGET_FRAMES"
log "RUN_MOBYWAT=$RUN_MOBYWAT"
log "DT_PS=$DT_PS"

touch "${INPUT_DIR}/GROMACS.protocol"
log "Created GROMACS.protocol file"

# MobyWat match tolerance (-mtol, Å): max reference-to-predicted oxygen distance
# that counts as a match. 1.5 is MobyWat's own default (manual Table 3.1).
MOBYWAT_MTOL="${MOBYWAT_MTOL:-1.5}"
log "MOBYWAT_MTOL=$MOBYWAT_MTOL"

case "${MOBYWAT_DEBUG:-0}" in
    ''|0|false|no|off) MOBYWAT_DEBUG_ENABLED=false ;;
    *)                 MOBYWAT_DEBUG_ENABLED=true ;;
esac

# --- TIMER SETUP ---
SECONDS=0
TIMEFILE="${INPUT_DIR}/${PDB_NAME}-mm-process-time.txt"

## GROMACS parameter helpers

write_cg_mdp() {
  local OUTFILE="$INPUT_DIR/gromacs-cg.mdp"
  local NSTEPS="${1:-250000}"

  cat > "$OUTFILE" <<EOF
; Modified gromacs-cg.mdp for Pseudo-PBC
define              = -DPOSRES -DPOSRES_WATER${EM_POSRES_DEFINE}
constraints         = none
integrator          = cg          ; Conjugate Gradient minimization
nsteps              = ${NSTEPS}      ; Max steps
nstlist             = 10
cutoff-scheme       = Verlet
ns_type             = simple      ; Use simple for minimization
rlist               = 333.3       ; Large cutoff for vacuum
coulombtype         = cutoff      ; Use cutoff with large radius for vacuum
rcoulomb            = 333.3       ; Large cutoff for vacuum
vdwtype             = cutoff      ; Use cutoff with large radius for vacuum
rvdw                = 333.3       ; Large cutoff for vacuum
emtol               = 750         ; Max force target
emstep              = 0.01        ;
EOF
}

write_md_mdp() {
  local OUTFILE="$INPUT_DIR/gromacs-md.mdp"
  local NSTEPS="${1:-500000}" # default is total 1 ns.
  local SAVE_EVERY_STEPS="${2:-500}"
  local DT="${3:-0.002}"

  cat > "$OUTFILE" <<EOF
; Modified gromacs-md.mdp for Pseudo-PBC
cpp                 = /usr/bin/cpp
define              = -DPOSRES${MD_POSRES_DEFINE}
constraints         = all-bonds
integrator          = md
dt                  = ${DT}
nsteps              = ${NSTEPS}
nstcomm             = 500
nstxout             = ${SAVE_EVERY_STEPS}
nstvout             = ${SAVE_EVERY_STEPS}
nstfout             = 0
nstlog              = 500
nstenergy           = 500
nstlist             = 10
ns_type             = grid
cutoff-scheme       = Verlet

; Pseudo-PBC / Vacuum Settings
coulombtype         = cutoff        ; Use cutoff for vacuum
rlist               = ${MD_CUTOFF_NM}         ; Large cutoff for vacuum
rcoulomb            = ${MD_CUTOFF_NM}         ; Large cutoff for vacuum
rvdw                = ${MD_CUTOFF_NM}         ; Large cutoff for vacuum

; Temperature Coupling
Tcoupl              = v-rescale
tc-grps             = non-Water Water   ; solute vs water: works for protein and nucleic-acid systems
tau_t               = 0.1 0.1
ref_t               = ${MD_TEMP_K} ${MD_TEMP_K}
energygrps          = non-Water Water

; NO Pressure Coupling for vacuum simulation

gen_vel             = yes           ; Generate initial velocities
gen_temp            = ${MD_TEMP_K}
gen_seed            = ${MD_SEED}       ; Fixed seed (env-overridable for replicate studies)
ld_seed             = ${MD_SEED}
EOF
}

write_st_mdp() {
  local OUTFILE="$INPUT_DIR/gromacs-st.mdp"
  local NSTEPS="${1:-50000}"

  cat > "$OUTFILE" <<EOF
; GROMACS Minimization in Vacuum (Pseudo-PBC)
;
define              = -DPOSRES -DPOSRES_WATER${EM_POSRES_DEFINE} ; Use if you have position restraints
integrator          = steep                    ; Steepest descent minimization
nsteps              = ${NSTEPS}                    ; Max steps (use more than 50k for safety)

; Neighbor searching parameters for pseudo-PBC
nstlist             = 10
cutoff-scheme       = Verlet
ns_type             = simple                   ; Simpler neighbor search for EM
rlist               = 333.3                    ; Neighbor list cutoff (must be large)

; Electrostatics and VdW for vacuum
coulombtype         = cutoff                   ; Simple cutoff
rcoulomb            = 333.3                    ; Large cutoff simulates vacuum (must be < 0.5 * Box Vector)
vdwtype             = cutoff                   ; Simple cutoff
rvdw                = 333.3                    ; Large cutoff simulates vacuum

; Energy minimizing settings
emtol               = 200.0                    ; Stop when the maximum force is below 200 kJ/mol/nm
emstep              = 0.01                     ; Initial step-size
EOF
}



# pdb2gmx only assigns chain letters when the system has 2+ chains, so a monomer arrives with a blank chain ID that no [xy...] target can select. Label it A in that case only
ensure_chain_labels() {
  local PDB="$1"
  if [[ -n "$(target_chain_ids "$PDB")" ]]; then
    return 0
  fi

  log "No chain IDs in $PDB; labeling as chain A"
  gmx editconf -label A -f "$PDB" -o "$PDB"
}

# Index with two named groups for confrms / trjconv -fit: "System" (all atoms) and
# "Fit" = protein C-alphas + nucleic-acid C4' atoms (one per residue in both, and
# present on both sides of the fit). Replaces the default numeric group 3, which is
# C-alpha only for proteins (for DNA/RNA it is SOL). MobyWat does no fitting itself,
# so this fit is what puts the frames back into the reference's coordinate frame.
# "and not resname CA": a kept calcium ion (pdb-preprocessor.py --target) is also atom CA.
FIT_SELECTION="\"System\" not name MW; \"Fit\" (name CA and not resname CA) or name \"C4'\""
write_fit_index() {
  local STRUCTURE="$1"
  local NDX="$2"
  gmx select -s "$STRUCTURE" -on "$NDX" -select "$FIT_SELECTION"
  if ! grep -q '^\[ Fit \]' "$NDX" || [[ "$(awk '/^\[ Fit \]/{f=1; next} /^\[/{f=0} f{n+=NF} END{print n+0}' "$NDX")" -eq 0 ]]; then
    log "ERROR: no CA or C4' atoms to fit on in $STRUCTURE"
    return 1
  fi
}

# Run MD replicas 1..N concurrently. Replica 1 writes the usual md.* files from md.tpr; replica R
# gets gromacs-md_rR.mdp (seed MD_SEED+R-1) and md_rR.*. Each mdrun gets nproc/N OpenMP threads.
run_md_replicas() {
  local N="$1" R NT RC=0
  local PIDS=()
  NT=$(( $(nproc) / N )); (( NT >= 1 )) || NT=1
  for ((R = 2; R <= N; R++)); do
    sed -E "s/^((gen|ld)_seed[[:space:]]*=[[:space:]]*)[0-9]+/\1$(( MD_SEED + R - 1 ))/" gromacs-md.mdp > "gromacs-md_r$R.mdp"
    gmx grompp -f "gromacs-md_r$R.mdp" -o "md_r$R" -po "mdout_r$R.mdp" -c after_cg.gro -r after_cg.gro -p topol.top -maxwarn 1 > "grompp_r$R.out" 2>&1 \
      || { log "ERROR: grompp failed for MD replica $R (see grompp_r$R.out)"; return 1; }
  done
  log "Running $N MD replicas concurrently, $NT threads each (seeds $MD_SEED..$(( MD_SEED + N - 1 )))"
  gmx mdrun -nt "$NT" -s md -o md.trr -c after_md.gro -g md.log -e ener.edr -cpo state.cpt > mdrun_r1.out 2>&1 &
  PIDS+=("$!")
  for ((R = 2; R <= N; R++)); do
    gmx mdrun -nt "$NT" -s "md_r$R" -o "md_r$R.trr" -c "after_md_r$R.gro" -g "md_r$R.log" -e "ener_r$R.edr" -cpo "state_r$R.cpt" > "mdrun_r$R.out" 2>&1 &
    PIDS+=("$!")
  done
  for R in "${!PIDS[@]}"; do
    wait "${PIDS[$R]}" || { log "ERROR: mdrun failed for MD replica $(( R + 1 )) (see mdrun_r$(( R + 1 )).out)"; RC=1; }
  done
  return "$RC"
}

# Append replicas 2..N to pbc3.xtc (replica 1). Each replica goes through the same whole/cluster/compact
# steps; its frame 0 (the shared start structure, already in replica 1) is skipped.
concat_md_replicas() {
  (( MD_REPLICAS > 1 )) || return 0
  local R B_PS
  local PARTS=(pbc3.xtc)
  B_PS="$(awk -v s="$SAVE_INTERVAL_PS" 'BEGIN { printf "%.6f", s / 2 }')"
  for ((R = 2; R <= MD_REPLICAS; R++)); do
    printf '0\n' | gmx trjconv -f "md_r$R.trr" -s md.tpr -o "pbc1_r$R.xtc" -pbc whole -b "$B_PS" || return 1
    printf 'non-Water\n0\n' | gmx trjconv -f "pbc1_r$R.xtc" -s md.tpr -o "pbc2_r$R.xtc" -pbc cluster || return 1
    printf 'non-Water\n0\n' | gmx trjconv -f "pbc2_r$R.xtc" -s md.tpr -o "pbc3_r$R.xtc" -center -pbc mol -ur compact || return 1
    PARTS+=("pbc3_r$R.xtc")
  done
  gmx trjcat -f "${PARTS[@]}" -cat -o pbc3_all.xtc || return 1
  mv -f pbc3_all.xtc pbc3.xtc
  MOBYWAT_FRAMES=$(( MOBYWAT_FRAMES * MD_REPLICAS ))
  log "Concatenated $MD_REPLICAS MD replicas into pbc3.xtc (MobyWat range 1-$MOBYWAT_FRAMES)"
}

## Ion masses for the crystal ions pdb-preprocessor.py keeps (opt out: MWDROP_KEEP_IONS=0)
#
# `gmx trjconv -s fit.pdb -fit` needs a mass for every atom. With a PDB as the structure
# GROMACS looks masses up in atommass.dat by residue/atom name, and the default file lists
# the ions only by element ("Mg", "Zn"), so a kept MG ion gets no mass and the fit aborts.
# GROMACS reads a library file from the working directory before its own copy, so we
# write a local atommass.dat = the default file + exact ion entries. The masses are the
# default file's own element values; they only let the step run, since the fit itself
# uses the CA / C4' "Fit" group.

# Succeeds when the PDB contains an ion that needs an explicit atommass.dat entry
# (K is left out: the default file already has a "K" entry).
has_ions() {
  local PDB="$1"
  awk '/^(ATOM|HETATM)/ {
         res = substr($0, 18, 3); gsub(/ /, "", res)
         if (res ~ /^(MG|ZN|NA|CA|CL)$/) found = 1
       }
       END { exit !found }' "$PDB"
}

# Path of the atommass.dat shipped with the installed GROMACS.
default_atommass_file() {
  local GMX_PREFIX
  GMX_PREFIX="$(gmx --version 2>/dev/null | awk -F': *' '/^Data prefix/ {print $2; exit}')"
  printf '%s/top/atommass.dat' "${GMXDATA:-$GMX_PREFIX/share/gromacs}"
}

write_atommass_dat() {
  local OUTFILE="$INPUT_DIR/atommass.dat"
  local DEFAULT_FILE
  DEFAULT_FILE="$(default_atommass_file)"
  [[ -f "$DEFAULT_FILE" ]] || { log "ERROR: default atommass.dat not found: $DEFAULT_FILE"; return 1; }

  cat "$DEFAULT_FILE" > "$OUTFILE"
  cat >> "$OUTFILE" <<EOF
; --- added by mwdrop gromacs.sh: kept crystal ions (residue name, atom name, mass) ---
MG   MG   24.30500   ; magnesium
ZN   ZN   65.39000   ; zinc
NA   NA   22.98970   ; sodium
CA   CA   40.07800   ; calcium (without this, atom CA would match carbon)
CL   CL   35.45300   ; chloride
EOF
}

ensure_ion_masses() {
  local PDB="$1"
  has_ions "$PDB" || return 0
  write_atommass_dat
  log "Wrote local atommass.dat with ion masses (ions present in $PDB)"
}

write_runtime() {
  local RC="$?"
  local ELAPSED="$SECONDS"
  report_unfinished_step "$RC"
  printf 'runtime for mm is %s seconds\n' "$ELAPSED" > "$TIMEFILE"
  log "Runtime written to $TIMEFILE: $ELAPSED seconds"
}
trap write_runtime EXIT

cd "$INPUT_DIR"
log "Changed working directory to: $INPUT_DIR"

log "Step 0: Reformatting PDB"
run_step "$SCRIPT_DIR"/format_pdb.py "$INPUT_PDB"

# --- 1. SETUP ---
log "Step 1: Running pdb2gmx (generate topology and initial structure)"
log "WATER_MODEL=$WATER_MODEL FORCE_FIELD=$FORCE_FIELD FIT_MODE=$FIT_MODE"
if [[ -d "$SCRIPT_DIR/forcefields/$FORCE_FIELD.ff" ]]; then
  ln -sfn "$SCRIPT_DIR/forcefields/$FORCE_FIELD.ff" "$INPUT_DIR/$FORCE_FIELD.ff"
fi
run_step gmx pdb2gmx -water "$WATER_MODEL" -ff "$FORCE_FIELD" -ignh -f "$INPUT_ABS" -o conf.gro
# 4-site water (tip4p, tip4pew, opc): pdb2gmx names the residue HO4, which residuetypes.dat does not
# list as water (so the default "Water"/"non-Water" groups would be wrong), and adds a massless MW site.
# Rename HO4 -> SOL, and keep MW out of every PDB/trajectory handed to wdrop or MobyWat: MobyWat
# treats every non-H water atom within -dmax of the target as a water position, so MW would count twice.
FOUR_SITE_WATER=0
if grep -q '^.\{5\}HO4 ' conf.gro; then
  FOUR_SITE_WATER=1
  sed -i -E 's/^(.{5})HO4  /\1SOL  /' conf.gro
  log "4-site water: renamed HO4 -> SOL in conf.gro; MW sites are left out of next_step.pdb and the MobyWat input"
fi
OUT_NDX_ARGS=()
OUT_GROUP="0"
write_out_index() {
  (( FOUR_SITE_WATER )) || return 0
  gmx select -s "$1" -on out.ndx -select '"non-Water" not resname SOL; "System" not name MW'
  OUT_NDX_ARGS=(-n out.ndx)
  OUT_GROUP="System"
}
if [[ -n "$MD_POSRES_FC" ]]; then
  log "MWDROP_MD_POSRES_FC=$MD_POSRES_FC: MD solute restraint constant (EM/CG keep 1000)"
  sed -i -E 's/^([[:space:]]*[0-9]+[[:space:]]+1)[[:space:]]+1000[[:space:]]+1000[[:space:]]+1000[[:space:]]*$/\1 POSRES_FC POSRES_FC POSRES_FC/' posre*.itp
fi
log "MD_TEMP_K=$MD_TEMP_K"

# --- 2. PREPARATION FOR PSEUDO-PBC ---
log "Step 2: Running editconf (prepare large cubic box for pseudo-PBC)"
run_step gmx editconf -f conf.gro -o conf_largebox.gro -c -d 0 -bt cubic -box 1000

# --- 3. ENERGY MINIMIZATION (EM) ---
log "Creating parameter file: gromacs-st.mdp"
write_st_mdp
log "Step 3: Running grompp for energy minimization (using gromacs-st.mdp)"
run_step gmx grompp -v -f "$INPUT_DIR/gromacs-st.mdp" -c conf_largebox.gro -r conf_largebox.gro -o em -p topol.top -maxwarn 2

log "Step 3: Running mdrun for energy minimization"
run_step gmx mdrun -v -s em -o em.trr -c after_em.gro -g em.log

# --- 4. CONSTRAINED MINIMIZATION / CONJUGATE GRADIENT (CG) ---
log "Creating parameter file: gromacs-cg.mdp"
write_cg_mdp 250000 # number of steps
log "Step 4a: Running grompp for conjugate gradient (using gromacs-cg.mdp)"
run_step gmx grompp -v -f "$INPUT_DIR/gromacs-cg.mdp" -c after_em.gro -r after_em.gro -o cg -p topol.top

log "Step 4b: Running mdrun for conjugate gradient"
run_step gmx mdrun -v -s cg -o cg.trr -c after_cg.gro -g cg.log

# --- 5 & 6. MOLECULAR DYNAMICS + FINAL FRAME ---
# MD (and the MobyWat trajectory it feeds) only runs when a positive MD duration is set.
# With duration 0 we skip MD entirely and take the CG-minimized structure as the
# final frame (used by the intermediate cycles of a multi-iteration run: wdrop + minimize only).
if md_enabled "$MD_DURATION"; then
  N_STEPS="$(ns_to_nsteps "$MD_DURATION" "$DT_PS")"
  TOTAL_TIME_PS="$(ns_to_ps "$MD_DURATION")"

  SAVE_EVERY_STEPS=$(( N_STEPS / TARGET_FRAMES ))
  if (( SAVE_EVERY_STEPS < 1 )); then
      SAVE_EVERY_STEPS=1
  fi

  ACTUAL_FRAMES=$(( (N_STEPS + SAVE_EVERY_STEPS - 1) / SAVE_EVERY_STEPS ))
  MOBYWAT_FRAMES=$(( N_STEPS / SAVE_EVERY_STEPS ))
  SAVE_INTERVAL_PS="$(steps_to_ps "$SAVE_EVERY_STEPS" "$DT_PS")"

  log "Step 5: Running molecular dynamics"
  log "MD_DURATION=$MD_DURATION ns"
  log "TOTAL_TIME_PS=$TOTAL_TIME_PS ps"
  log "N_STEPS=$N_STEPS"
  log "SAVE_EVERY_STEPS=$SAVE_EVERY_STEPS steps"
  log "SAVE_INTERVAL_PS=$SAVE_INTERVAL_PS ps"
  log "Expected saved frames ~= $ACTUAL_FRAMES (MobyWat range 1-$MOBYWAT_FRAMES)"
  log "Creating parameter file: gromacs-md.mdp"
  write_md_mdp "$N_STEPS" "$SAVE_EVERY_STEPS" "$DT_PS"
  log "Step 5a: Running grompp for molecular dynamics (using gromacs-md.mdp)"
  run_step gmx grompp -f "$INPUT_DIR/gromacs-md.mdp" -o md -c after_cg.gro -r after_cg.gro -p topol.top -maxwarn 1

  log "Step 5b: Running mdrun for molecular dynamics"
  if should_run_mobywat "$MD_DURATION" "$RUN_MOBYWAT" && (( MD_REPLICAS > 1 )); then
    run_step run_md_replicas "$MD_REPLICAS"
  else
    run_step gmx mdrun -v -s md -o md.trr -c after_md.gro -g md.log
  fi

  # --- 6. POST-PROCESSING (Cleaning up the trajectory) ---
  log "Step 6a: Running trjconv for PBC correction (pbc whole)"
  run_step gmx trjconv -f md.trr -s md.tpr -o pbc_whole.xtc -pbc whole <<EOF
0
EOF

  log "Step 6b: Running trjconv for compact system output"
  run_step gmx trjconv -f pbc_whole.xtc -s md.tpr -o system_compact.xtc -center -pbc mol -ur compact -boxcenter zero <<EOF
non-Water
0
EOF

  log "Step 6c: Creating final frame PDB file"
  END_PS="$TOTAL_TIME_PS" # We need this because we introduced time params
  run_step write_out_index md.tpr
  run_step gmx trjconv -f system_compact.xtc -s md.tpr "${OUT_NDX_ARGS[@]}" -o next_step.pdb -b "$END_PS" -e "$END_PS" <<EOF
$OUT_GROUP
EOF
else
  log "Step 5-6: MD disabled (MD_DURATION=0); recentering CG-minimized structure as final frame"

  # center protein (group 1), compact, move box origin to zero, output System (group 0)
  run_step write_out_index cg.tpr
  run_step gmx trjconv -f after_cg.gro -s cg.tpr "${OUT_NDX_ARGS[@]}" -o next_step.pdb -center -pbc mol -ur compact -boxcenter zero <<EOF
non-Water
$OUT_GROUP
EOF
fi

log "Step 7: Post processing PDB"
run_step "$SCRIPT_DIR"/format_pdb.py "$INPUT_DIR/next_step.pdb"

if ! should_run_mobywat "$MD_DURATION" "$RUN_MOBYWAT"; then
  if ! md_enabled "$MD_DURATION"; then
    log "MD disabled (MD_DURATION=0); skipping trajectory PDB generation and MobyWat"
  else
    log "Intermediate cycle (RUN_MOBYWAT=0); MD ran but skipping trajectory PDB generation and MobyWat"
  fi
  log "gromacs.sh completed successfully"
  exit 0
fi

#log "Step 9: Post processing, creating MobyWat compatible file trajectory file."
#cp system_compact.xtc mobywat_input.xtc
#cp after_md.gro mobywat_input.gro


log "Step 8: Running mobywat"
if [[ -n "${REFERENCE_PDB:-}" ]]; then

  SYSTEM_REF_PDB="system_ref.pdb"
  cp ${REFERENCE_PDB} ${SYSTEM_REF_PDB}

  log "Making sure Reference PDB is compatible with mobywat."
  run_step "${SCRIPT_DIR}/pdb-preprocessor.py" --reference ${SYSTEM_REF_PDB}


  run_step gmx trjconv -f md.trr -s md.tpr -o pbc1.xtc -pbc whole << EOF
0
EOF

  run_step gmx trjconv -f pbc1.xtc -s md.tpr -o pbc2.xtc -pbc cluster << EOF
non-Water
0
EOF

  run_step gmx trjconv -f pbc2.xtc -s md.tpr -o pbc3.xtc -center -pbc mol -ur compact << EOF
non-Water
0
EOF
  run_step concat_md_replicas

  run_step write_fit_index system_ref.pdb fit_ref.ndx
  run_step write_fit_index md.tpr fit_tpr.ndx

  run_step gmx confrms -one -f1 system_ref.pdb -n1 fit_ref.ndx -f2 md.tpr -n2 fit_tpr.ndx -o fit.pdb << EOF
Fit
Fit
EOF

  run_step ensure_chain_labels fit.pdb
  run_step ensure_ion_masses fit.pdb

  run_step gmx trjconv -f pbc3.xtc -s fit.pdb -n fit_tpr.ndx -o system.xtc -fit "$FIT_MODE" << EOF
Fit
System
EOF

  run_step gmx trjconv -f pbc3.xtc -s fit.pdb -n fit_tpr.ndx -o system_tpy.pdb -b 0 -e 0 -fit "$FIT_MODE" << EOF
Fit
System
EOF

  log "REFERENCE_PDB is present and non-empty: $REFERENCE_PDB, VALIDATION MODE!"

  MOBYWAT_TARGET="$(mobywat_target_spec system_tpy.pdb)"
  MOBYWAT_REF_TARGET="$(mobywat_target_spec "$SYSTEM_REF_PDB")"
  log "MobyWat target: trajectory $MOBYWAT_TARGET, reference $MOBYWAT_REF_TARGET"

  run_step "${SCRIPT_DIR}"/add-mobywat-analysis-params.sh ${SYSTEM_REF_PDB} "$MOBYWAT_REF_TARGET"

  log "Remove TER operator ID if present from ${SYSTEM_REF_PDB}"
  run_step "${SCRIPT_DIR}"/remove-ter-id.sh ${SYSTEM_REF_PDB}

  log "Running mobywat validation"

else
  log "REFERENCE_PDB is missing or empty, PREDICTION MODE!"
  log "Running mobywat prediction"
  run_step gmx trjconv -f md.trr -s md.tpr -o pbc1.xtc -pbc whole << EOF
0
EOF

  run_step gmx trjconv -f pbc1.xtc -s md.tpr -o pbc2.xtc -pbc cluster << EOF
non-Water
0
EOF

  run_step gmx trjconv -f pbc2.xtc -s md.tpr -o pbc3.xtc -center -pbc mol -ur compact << EOF
non-Water
0
EOF
  run_step concat_md_replicas

  run_step write_fit_index md.tpr fit_tpr.ndx

  run_step gmx trjconv -f pbc3.xtc -s md.tpr -n fit_tpr.ndx -o system.xtc -fit "$FIT_MODE" << EOF
Fit
System
EOF

  run_step gmx trjconv -f pbc3.xtc -s md.tpr -n fit_tpr.ndx -o system_tpy.pdb -b 0 -e 0 -fit "$FIT_MODE" << EOF
Fit
System
EOF

  run_step ensure_chain_labels system_tpy.pdb

  MOBYWAT_TARGET="$(mobywat_target_spec system_tpy.pdb)"
  log "MobyWat target: trajectory $MOBYWAT_TARGET (prediction only)"
fi

# RMSD atom for O_system_rmst.txt: CA for proteins, C4' for DNA/RNA (patched MobyWat)
export MOBYWAT_RMS_ATOM="$(mobywat_rms_atom system_tpy.pdb)"
log "MOBYWAT_RMS_ATOM=$MOBYWAT_RMS_ATOM"

run_step mobywat -t "$MOBYWAT_TARGET" -w Auto -n "1-$MOBYWAT_FRAMES" -mtol "$MOBYWAT_MTOL" -m Prediction -cls MER -v Diagnostic

if [[ "$MOBYWAT_DEBUG_ENABLED" == true && -n "${REFERENCE_PDB:-}" ]]; then
        MOBYWAT_ANALYSIS_T0=$SECONDS
        if ! run_step mobywat -t "$MOBYWAT_TARGET" -w Auto -n "1-$MOBYWAT_FRAMES" -mtol "$MOBYWAT_MTOL" -m Analysis; then
                log "WARNING: MobyWat Analysis failed; research.sh's sr_frame_* columns will be empty."
        fi
        log "MobyWat Analysis runtime: $(( SECONDS - MOBYWAT_ANALYSIS_T0 )) seconds"
fi

log "gromacs.sh completed successfully"