# SPA_Processing_tools-Comparing particle numbers of different classifications

A collection of browser-based tools for single-particle cryo-EM processing, built around cryoSPARC workflows.

**Author:** Radhika Khera  
**Institution:** HHMI/UC Berkeley  
**Contact:** rakhera@berkeley.edu/radhikakhera12@gmail.com

---

## Tools

### 1. Particle Overlap Analyzer (`cryosparc_overlap.html`)

An interactive, browser-based tool for comparing 3D classification results across multiple cryoSPARC jobs. Useful when testing different classification parameters (e.g. filter resolution) on the same particle set and wanting to understand how particles move between classes.

**Features:**
- **Sankey flow diagram** — visualize particle flow across jobs; click any class block to see where its particles go
- **Trajectory tracking** — enumerate every unique path a particle takes across all jobs (e.g. Class 01 → Class 03 → Class 00)
- **Pairwise heatmaps** — overlap matrices between any two jobs, with interactive job selection
- **Global matrix** — all classes from all jobs in one table
- **Class notes** — right-click any class to tag it (⭐ Important, ✅ Good class, ⚠️ Junk, etc.) and add free-text notes; export notes as .txt
- **Save/load sessions** — save your entire workspace (jobs, overlaps, notes) to a .json file and reload it later without re-uploading .cs files
- **Particle image viewer** — view actual particle images sampled from each class (requires `export_particles.py`)
- **Themes** — light ☀️, dark 🌙, and warm 🌿

**No installation required.** Download the `.html` file and open it in any modern browser. All processing happens locally — no data leaves your machine.

---

### 2. Particle Image Exporter (`export_particles.py`)

A Python script that reads per-class `.cs` files and extracts particle images from the referenced `.mrcs` stacks, packaging them into a single `particles.json` for the Particle viewer tab.

**Requirements:**
```bash
pip install numpy pillow
```

**Usage:**
```bash
python export_particles.py \
  --job-a  J12_particles_class_00_alignments3D.cs \
           J12_particles_class_01_alignments3D.cs \
  --job-b  J18_particles_class_00_alignments3D.cs \
           J18_particles_class_01_alignments3D.cs \
  --names-a "Class 00" "Class 01" \
  --names-b "Class 00" "Class 01" \
  --n 100 \
  --out particles.json
```

| Argument | Description |
|---|---|
| `--job-a` | Per-class `.cs` files for Job A (space-separated) |
| `--job-b` | Per-class `.cs` files for Job B (space-separated) |
| `--names-a` | Class names for Job A |
| `--names-b` | Class names for Job B |
| `--n` | Number of particles to sample per class (default: 100) |
| `--lowpass` | Optional lowpass filter, fraction of Nyquist 0–1 (default: off) |
| `--size` | Thumbnail size in pixels (default: 128) |
| `--out` | Output JSON path (default: `particles.json`) |

---

## Workflow

### Getting the right files from cryoSPARC

1. Open your 3D classification job in the cryoSPARC web UI
2. Go to the **Outputs** tab
3. For each class, click `particles_class_XX` → **Download**
4. The downloaded file will be named something like `J12_particles_class_00_alignments3D.cs`

### Using the Particle Overlap Analyzer

1. Open `cryosparc_overlap.html` in your browser (Chrome or Firefox recommended)
2. Click **Add job** for each classification run and give it a descriptive name (e.g. `Filter 8Å`)
3. Drop **all class `.cs` files at once** into that job's drop zone
4. Repeat for each job
5. Drag the **⠿** handle to reorder jobs into the sequence you want
6. Use the tabs to explore:
   - **Sankey flow** — click a class block to see its ribbons
   - **Trajectories** — click Compute to enumerate particle paths
   - **Pairwise heatmaps** — select any two jobs to compare
   - **Notes** — right-click any class block to annotate it
7. Use **Save session** in the sidebar to save your work and reload it later

---

## Interpreting the Sankey Flow Diagram

- Each **column** is a job (left to right in the order you set)
- Each **colored block** is a class — taller block = more particles
- **Ribbons** appear when you click a class, showing where its particles go in adjacent (or all) jobs
- A **wide ribbon** = many shared particles; a **thin ribbon** = few
- **Dimmed blocks** are unconnected to your selected class
- A **✎ badge** on a block means you have a note on that class

---

## Notes

- All overlap computation is done in the browser using the particle UIDs stored in the `.cs` files — no raw image data is needed for the overlap analysis
- The `.cs` files from cryoSPARC are numpy binary format; the tool parses them directly without requiring cryoSPARC or Python to be installed
- Session files can be large (1–20 MB) depending on the number of particles, since they store all UIDs

---

## Planned additions

- Support for cryoSPARC heterogeneous refinement outputs
- Per-class resolution estimate display
- Export of selected class particle sets

---

## Citation

If you use these tools in your work, please cite this repository:

```
Khera, R. (2026). SPA processing Tools. UC Berkeley.
GitHub: https://github.com/rakhera/cryosparc-tools
```

---

## License

MIT License — free to use, modify, and share with attribution.
