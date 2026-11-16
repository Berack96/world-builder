# Specifica Tecnica Completa: Libreria Rust di Generazione Planetaria Multi-Topologia

> **Istruzioni per l'LLM:** Questo documento costituisce la specifica architetturale, matematica e operativa per estrarre e generalizzare il motore di generazione procedurale del mondo di `CivGame` (`native/crates/civ_worldgen` e schemi `config/worldgen/*.yaml`) in una libreria Rust pura, deterministica, data-driven e indipendente dal motore di rendering, capace di operare su multiple topologie spaziali — sia regolari che perturbate o completamente irregolari — tramite un'unica pipeline su grafo metrico.

## 1. Visione e Principi Architetturali

L'obiettivo è costruire un crate Rust standalone (es. `hexaworld` o `civ_worldgen` pubblicato separatamente) che generi pianeti e mondi completi — dalla tassellazione geometrica fino a tettonica, elevazione, idrologia, clima, correnti marine, biomi, regioni geografiche e distribuzione di risorse/siti — supportando diverse topologie e gradi di organicità attraverso una singola implementazione degli algoritmi geofisici.

### Pilastri Progettuali

1. **Astrazione su Grafo Metrico (`WorldGraph`):** Gli algoritmi di simulazione non devono mai assumere una griglia cartesiana 2D, una griglia esagonale regolare né una sfera. Operano esclusivamente su un grafo non orientato (rappresentato come archi diretti simmetrici) arricchito da proprietà metriche e differenziali pre-calcolate (aree $A_i$, distanze $d_{ij}$, lunghezze dei lati condivisi $l_{ij}$).

2. **Preset Topologici Tipizzati (`Tessellation`):** Per evitare combinazioni geometricamente impossibili (es. una sfera tassellata interamente con esagoni viola la caratteristica di Eulero $\chi = V - E + F = 2$), l'utente seleziona un preset strutturale valido vincolato da un limite massimo di celle (`max_cells`), scegliendo tra:
   * **Griglie Regolari o Perturbate (*Jittered*):** topologia combinatoria fissa con possibilità di perturbare casualmente i centri (`jitter`) per rompere l'effetto scacchiera mantenendo celle quasi-uniformi.
   * **Tassellazioni Libere (*Irregular Voronoi / Blue Noise*):** nessun reticolo sottostante; i centri vengono campionati tramite *Poisson Disk Sampling* e rilassati tramite algoritmo di Lloyd, producendo celle poligonali convessi completamente organiche.

3. **Layout Data-Oriented (SoA - Structure of Arrays):** Tutti i campi delle celle e degli archi sono memorizzati in vettori contigui (`Vec<T>`) indicizzati da `CellId(u32)` e `EdgeId(u32)` per massimizzare la località della cache CPU, abilitare il parallelismo deterministico e ridurre l'impronta di memoria.

4. **Trasporto Vettoriale su Varietà (Tangent Frames):** Per simulare venti, correnti oceaniche e deriva delle placche in modo uniforme su sfere, piani, tori e anelli, ogni cella espone una base ortonormale tangente locale $(\vec{e}_{\text{east}}, \vec{e}_{\text{north}})$.

5. **Determinismo Bit-a-Bit:** A parità di `seed` e configurazione YAML, la libreria deve produrre esattamente lo stesso risultato su qualsiasi piattaforma (Windows, Linux, macOS, WASM).

## 2. Contratti Dati e API Rust

Il crate deve esporre un'API ergonomica basata sul pattern Builder, separando la costruzione della topologia dalla simulazione fisica.

```rust
use glam::{Vec2, Vec3};
use serde::{Deserialize, Serialize};

/// Identificatore denso di una cella (nodo del grafo duale).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct CellId(pub u32);

/// Identificatore denso di un semi-arco orientato (i -> j).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct EdgeId(pub u32);

/// Preset topologici geometricamente validi (regolari, jittered e Voronoi liberi).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub enum Tessellation {
    // --- Griglie Regolari / Jittered ---
    /// Poliedro di Goldberg su sfera: esagoni + 12 pentagoni.
    /// `jitter` in [0.0, 0.45] perturba i vertici primari prima dell'estrazione duale.
    GoldbergSphere { max_cells: usize, jitter: f32 },
    /// Cubo sferico proiettato/rilassato: celle quadrangolari + 8 vertici a valenza 3.
    QuadSphere { max_cells: usize },
    /// Griglia planare esagonale finita con bordi aperti e jitter opzionale in [0.0, 0.45].
    PlanarHex { max_cells: usize, aspect_ratio: f32, jitter: f32 },
    /// Griglia planare quadrata finita 4-connessa con bordi aperti.
    PlanarSquare { max_cells: usize, aspect_ratio: f32 },
    /// Griglia esagonale periodica su entrambi gli assi (topologia toroidale).
    TorusHex { max_cells: usize, jitter: f32 },
    /// Topologia cilindrica (Ringworld): periodica sull'asse longitudinale, chiusa sui bordi.
    RingHex { max_cells: usize, width_ratio: f32, jitter: f32 },

    // --- Tassellazioni Libere (Blue Noise + Duale di Voronoi) ---
    /// Sfera tassellata tramite campionamento Blue Noise + rilassamento di Lloyd + Voronoi sferico.
    VoronoiSphere { max_cells: usize },
    /// Piano finito tassellato tramite Poisson Disk Sampling + Voronoi planare.
    VoronoiPlane { max_cells: usize, aspect_ratio: f32 },
    /// Toro bidimensionale tassellato tramite Poisson Disk Sampling periodico + Voronoi.
    VoronoiTorus { max_cells: usize },
    /// Anello cilindrico tassellato tramite Poisson Disk Sampling periodico in longitudine.
    VoronoiRing { max_cells: usize, width_ratio: f32 },
}

/// Grafo metrico e geometrico della superficie del mondo (layout SoA + CSR).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct WorldGraph {
    pub tessellation: Tessellation,
    pub cell_count: u32,

    // --- Adiacenza in formato Compressed Sparse Row (CSR) ---
    /// Offset in `edge_to` per ogni cella (lunghezza: cell_count + 1).
    pub cell_edge_offsets: Vec<u32>,
    /// Cella destinazione j per ogni semi-arco e = (i -> j).
    pub edge_to: Vec<CellId>,
    /// Semi-arco gemello opposto (j -> i) per ogni semi-arco (i -> j).
    pub edge_twin: Vec<EdgeId>,

    // --- Proprietà Metriche degli Archi ---
    /// Distanza geodetica/metrica tra i centroidi/generatori di i e j (d_ij > 0).
    pub edge_distance: Vec<f32>,
    /// Lunghezza del lato poligonale condiviso tra i e j (l_ij > 0).
    pub edge_shared_length: Vec<f32>,

    // --- Proprietà Geometriche e Differenziali delle Celle ---
    /// Posizione del centroide nello spazio di embedding (normalizzato in [-1, 1]^3).
    pub cell_position: Vec<Vec3>,
    /// Normale superficiale uscente unitaria.
    pub cell_normal: Vec<Vec3>,
    /// Versore tangente locale verso Est (ortogonale a cell_normal).
    pub cell_tangent_east: Vec<Vec3>,
    /// Versore tangente locale verso Nord (ortogonale a cell_normal e cell_tangent_east).
    pub cell_tangent_north: Vec<Vec3>,
    /// Area superficiale della cella (A_i > 0).
    pub cell_area: Vec<f32>,
    /// Latitudine fisica normalizzata in [-1.0 (Polo Sud), +1.0 (Polo Nord)].
    pub cell_latitude: Vec<f32>,
    /// True se la cella giace sul bordo esterno di una topologia non chiusa.
    pub cell_is_boundary: Vec<bool>,

    // --- Geometria Duale per Rendering (Poligoni delle Celle) ---
    /// Vertici 3D dei poligoni duali (angoli delle celle).
    pub dual_vertices: Vec<Vec3>,
    /// Offset in `cell_polygon_vertices` per ogni cella (lunghezza: cell_count + 1).
    pub cell_polygon_offsets: Vec<u32>,
    /// Indici in `dual_vertices` ordinati in senso antiorario rispetto a `cell_normal`.
    pub cell_polygon_vertices: Vec<u32>,
}

/// Output completo della generazione planetaria.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GeneratedWorld {
    pub seed: u64,
    pub graph: WorldGraph,
    pub tectonics: TectonicsLayer,
    pub elevation: ElevationLayer,
    pub hydrology: HydrologyLayer,
    pub climate: ClimateLayer,
    pub biomes: BiomeLayer,
    pub regions: RegionLayer,
    pub placement: PlacementLayer,
}
```

### Firma del Builder

```rust
pub struct PlanetBuilder {
    seed: u64,
    tessellation: Tessellation,
    config: WorldgenConfig,
    lloyd_iterations: Option<u32>,
}

impl PlanetBuilder {
    pub fn new(tessellation: Tessellation, seed: u64) -> Self;
    pub fn with_config(mut self, config: WorldgenConfig) -> Self;
    /// Sovrascrive il numero di iterazioni di rilassamento di Lloyd
    /// (default: 0 per griglie regolari, 1 per jittered, 3 per Voronoi liberi).
    pub fn with_lloyd_relaxation(mut self, iterations: u32) -> Self;
    pub fn build(self) -> Result<GeneratedWorld, WorldgenError>;
}
```

## 3. Specifica Matematica delle Topologie

Ogni variante di `Tessellation` deve implementare un costruttore deterministico che popola `WorldGraph` rispettando le seguenti definizioni matematiche:

| Preset | Numero Celle ($N$) | Embedding & Posizione | Distanza $d_{ij}$ e Bordi | Latitudine $\phi_i \in [-1, 1]$ | Base Tangente $(\vec{e}_{\text{east}}, \vec{e}_{\text{north}})$ |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **`GoldbergSphere`** | $N = 10 \cdot f^2 + 2$ con $f \ge 1$ massimo tale che $N \le \text{max\_cells}$ | Sfera unitaria $S^2 \subset [-1, 1]^3$ (duale di icosaedro suddiviso a frequenza $f$, con eventuale jitter) | Lunghezza d'arco geodetica $\arccos(\vec{p}_i \cdot \vec{p}_j)$; nessun bordo | $\phi_i = \frac{2}{\pi} \arcsin(p_{i,y})$ | $\vec{e}_{\text{east}} = \text{norm}(\vec{y} \times \vec{n}_i)$, $\vec{e}_{\text{north}} = \vec{n}_i \times \vec{e}_{\text{east}}$ (con fallback ai poli) |
| **`QuadSphere`** | $N = 6 \cdot s^2$ con $s \ge 1$ massimo tale che $N \le \text{max\_cells}$ | Sfera unitaria $S^2 \subset [-1, 1]^3$ (cubo $s \times s$ per faccia proiettato con mappatura equi-angolare) | Lunghezza d'arco geodetica $\arccos(\vec{p}_i \cdot \vec{p}_j)$; nessun bordo | $\phi_i = \frac{2}{\pi} \arcsin(p_{i,y})$ | Identica a `GoldbergSphere` |
| **`PlanarHex`** | Griglia $W \times H \le \text{max\_cells}$ con $W/H \approx \text{aspect\_ratio}$ | Piano $z = 0$, $(x, y) \in [-1, 1]^2$ (coordinate assiali sfalsate + jitter opzionale) | Distanza euclidea $\Vert\vec{p}_i - \vec{p}_j\Vert_2$; celle perimetrali con `cell_is_boundary = true` | $\phi_i = p_{i,y}$ (oppure $\Vert p_{i,y}\Vert$ se configurato come emisfero) | $\vec{e}_{\text{east}} = (1, 0, 0)$, $\vec{e}_{\text{north}} = (0, 1, 0)$, $\vec{n}_i = (0, 0, 1)$ |
| **`PlanarSquare`** | Griglia $W \times H \le \text{max\_cells}$ con $W/H \approx \text{aspect\_ratio}$ | Piano $z = 0$, $(x, y) \in [-1, 1]^2$ (4-connessa) | Distanza euclidea $\Vert\vec{p}_i - \vec{p}_j\Vert_2$; celle perimetrali con `cell_is_boundary = true` | $\phi_i = p_{i,y}$ | $\vec{e}_{\text{east}} = (1, 0, 0)$, $\vec{e}_{\text{north}} = (0, 1, 0)$, $\vec{n}_i = (0, 0, 1)$ |
| **`TorusHex`** | Griglia esagonale periodica $W \times H \le \text{max\_cells}$ ($W, H$ pari) | Coordinate parametriche $(u, v) \in [-1, 1]^2$ con wrapping su entrambi gli assi + jitter opzionale | Distanza euclidea sul dominio con minimo immagini ($\Delta u_{\text{wrap}}, \Delta v_{\text{wrap}}$); nessun bordo | $\phi_i = \cos(\pi \cdot v_i)$ (ciclica continua senza cuciture) | $\vec{e}_{\text{east}} = (1, 0, 0)$, $\vec{e}_{\text{north}} = (0, 1, 0)$, $\vec{n}_i = (0, 0, 1)$ |
| **`RingHex`** | Cilindro esagonale $W \times H \le \text{max\_cells}$ con $H/W \approx \text{width\_ratio}$ | Cilindro di raggio $1$ in $[-1, 1]^3$: $(\cos\theta, y, \sin\theta)$ + jitter opzionale | Distanza cilindrica $(\Delta\theta, \Delta y)$; periodico in $\theta$, `cell_is_boundary = true` sui bordi $\pm y_{\max}$ | $\phi_i = y_i / y_{\max}$ | $\vec{e}_{\text{east}} = (-\sin\theta, 0, \cos\theta)$, $\vec{e}_{\text{north}} = (0, 1, 0)$ |
| **`VoronoiSphere`** | $N \approx \text{max\_cells}$ punti campionati via Blue Noise sferico | Sfera unitaria $S^2 \subset [-1, 1]^3$ (duale di Delaunay sferica con valenza variabile $k \in [4, 9]$) | Lunghezza d'arco geodetica $\arccos(\vec{p}_i \cdot \vec{p}_j)$; nessun bordo | $\phi_i = \frac{2}{\pi} \arcsin(p_{i,y})$ | Identica a `GoldbergSphere` |
| **`VoronoiPlane`** | $N \approx \text{max\_cells}$ punti via Poisson Disk 2D in $[-1, 1]^2$ | Piano $z = 0$, $(x, y) \in [-1, 1]^2$ (poligoni Voronoi clippati al rettangolo) | Distanza euclidea $\Vert\vec{p}_i - \vec{p}_j\Vert_2$; celle clippate sul perimetro con `cell_is_boundary = true` | $\phi_i = p_{i,y}$ | $\vec{e}_{\text{east}} = (1, 0, 0)$, $\vec{e}_{\text{north}} = (0, 1, 0)$, $\vec{n}_i = (0, 0, 1)$ |
| **`VoronoiTorus`** | $N \approx \text{max\_cells}$ punti via Poisson Disk periodico su $[-1, 1]^2$ | Coordinate parametriche $(u, v) \in [-1, 1]^2$ con wrapping periodico su entrambi gli assi | Distanza euclidea con minimo immagini; nessun bordo | $\phi_i = \cos(\pi \cdot v_i)$ | $\vec{e}_{\text{east}} = (1, 0, 0)$, $\vec{e}_{\text{north}} = (0, 1, 0)$, $\vec{n}_i = (0, 0, 1)$ |
| **`VoronoiRing`** | $N \approx \text{max\_cells}$ punti via Poisson Disk periodico in $\theta$ | Cilindro di raggio $1$ in $[-1, 1]^3$: $(\cos\theta, y, \sin\theta)$ | Distanza cilindrica $(\Delta\theta, \Delta y)$; periodico in $\theta$, `cell_is_boundary = true` ai bordi $\pm y_{\max}$ | $\phi_i = y_i / y_{\max}$ | $\vec{e}_{\text{east}} = (-\sin\theta, 0, \cos\theta)$, $\vec{e}_{\text{north}} = (0, 1, 0)$ |

### 3.1 Costruzione Duale di Voronoi, Jitter e Circocentri

Per supportare sia i preset `jitter > 0` sia le topologie `Voronoi*` senza introdurre distorsioni nei calcoli fisici, lo Stadio 1 deve rispettare tre vincoli geometrici:

1. **Perturbazione Limitata (*Jitter*):** Nei preset regolari con `jitter > 0.0`, il parametro viene clampato in $[0.0, 0.45]$. Ogni punto generatore iniziale $\vec{g}_i$ viene spostato deterministicamente (tramite PRNG derivato da `seed` e indice) lungo il piano tangente locale di un vettore casuale di modulo $\le \text{jitter} \cdot \bar{d}$ (e ri-proiettato su $S^2$ o sul cilindro nel caso di sfera e anello). Il limite superiore $0.45$ impedisce l'inversione dei triangoli di Delaunay.
2. **Campionamento Blue Noise per Topologie Libere (`Voronoi*`):** È **vietato** generare punti tramite *white noise* uniforme puro, poiché produce triangoli estremamente acuti (*sliver triangles*) con lati duali nulli o invertiti. I punti iniziali devono essere generati tramite **Poisson Disk Sampling** (con raggio minimo $r_{\min} \approx 0.75 \sqrt{\frac{A_{\text{tot}}}{N}}$) oppure tramite reticolo di Fibonacci perturbato su sfera, seguiti da almeno **2–4 iterazioni di rilassamento di Lloyd**.
3. **Circocentri Obbligatori (Ortogonalità di Voronoi):** Nelle tassellazioni con `jitter > 0` o `Voronoi*`, i vertici dei poligoni duali (`dual_vertices`) **devono essere i circocentri** (non i baricentri) dei triangoli di Delaunay (circocentri sferici $\text{norm}((\vec{p}_b - \vec{p}_a) \times (\vec{p}_c - \vec{p}_a))$ su sfera). L'uso dei circocentri garantisce che il segmento che unisce due generatori adiacenti sia perpendicolare al lato poligonale condiviso $l_{ij}$ ($\vec{p}_j - \vec{p}_i \perp \vec{e}_{\text{dual}}$), condizione necessaria per l'accuratezza agli elementi/volumi finiti dell'idrologia e della diffusione climatica.
4. **Algoritmi di Triangolazione per Varietà:**
   * **`VoronoiPlane`:** Triangolazione diretta in $\mathbb{R}^2$ tramite il crate `delaunator` e clipping dei poligoni di Voronoi lungo i bordi $[-1, 1]^2$.
   * **`VoronoiTorus` / `VoronoiRing`:** Replica periodica dei punti generatori in una finestra $3 \times 3$ (per il toro) o $3 \times 1$ lungo l'asse longitudinale (per l'anello), triangolazione tramite `delaunator` ed estrazione dei soli triangoli/archi incidenti ai punti della cella centrale.
   * **`VoronoiSphere`:** Proiezione stereografica dei punti da $S^2 \setminus \{\text{Polo Nord}\}$ su $\mathbb{R}^2$, triangolazione planare tramite `delaunator`, ri-proiezione inversa su $S^2$ e chiusura dell'inviluppo convesso esterno connettendo tutti i vertici di bordo al punto polare nord.

## 4. Pipeline Completa di Generazione (8 Stadi)

La pipeline riproduce e generalizza l'intera architettura modulare già delineata in `CivGame` (`config/worldgen/*.yaml`):

### Stadio 1: Costruzione del Grafo e Ottimizzazione Spaziale

* **Tassellazione Regolare, Jittered e Voronoi (`graph/icosphere.rs`, `graph/voronoi.rs`, `graph/poles.rs`):** Costruzione della mesh primitiva e duale secondo il preset `Tessellation` scelto, calcolando aree $A_i$, distanze $d_{ij}$ e lunghezze dei lati condivisi $l_{ij}$ tramite circocentri.
* **Rilassamento di Lloyd (`graph/relax.rs`):** Applicazione di $k$ iterazioni di *Lloyd relaxation* (spostamento di ciascun generatore verso il baricentro ponderato del proprio poligono di Voronoi e ri-proiezione sulla varietà) per uniformare le aree $A_i$ sia intorno ai 12 pentagoni della `GoldbergSphere` sia nelle mesh libere `Voronoi*`.
* **Ordinamento Cache-Friendly (`graph/ordering.rs`):** Riordinamento dei `CellId` lungo una curva di riempimento dello spazio (es. *Morton Z-order* o BFS locale) prima di congelare il `WorldGraph`, garantendo che celle topologicamente vicine siano contigue in RAM.

### Stadio 2: Tettonica delle Placche (`tectonics/`)

* **Partizionamento (`partition.rs`):** Selezione deterministica di $P$ semi di placca e crescita tramite *multi-source Dijkstra* su `WorldGraph` perturbando il costo degli archi $d_{ij}$ con noise coerente 3D/4D (campionato senza cuciture anche su toro/anello) per generare margini frastagliati naturali.
* **Cinematica (`mod.rs`):** Assegnazione a ciascuna placca della crosta (`Continental` vs `Oceanic`) e di un moto:
  * Su topologie sferiche: asse di Eulero $\vec{\omega}_p$ e velocità angolare; velocità locale $\vec{v}_i = \vec{\omega}_p \times \vec{p}_i$.
  * Su topologie planari/periodiche: vettore velocità 2D $\vec{v}_p$ proiettato sulla base tangente $(\vec{e}_{\text{east}}, \vec{e}_{\text{north}})$.
* **Margini e Uplift (`boundaries.rs`, `uplift.rs`):** Per ogni arco di confine tra placche diverse, calcolo della convergenza $c_{ij} = (\vec{v}_i - \vec{v}_j) \cdot \hat{u}_{ij}$ e del taglio tangenziale. Classificazione in margini convergenti (subduzione oceanica-continentale, orogenesi continentale-continentale, archi insulari), divergenti (dorsali medio-oceaniche, rift continentali) e trasformi. Propagazione dello stress verso l'interno delle placche tramite decadimento esponenziale/gaussiano in funzione della distanza geodetica dal margine.

### Stadio 3: Campo Altimetrico e Oceani (`elevation/`)

* **Composizione del Campo (`field.rs`, `ocean.rs`, `detail.rs`):** Combinazione della quota base crostale, dell'uplift tettonico e del noise frattale multi-ottava (fBm / Ridged Multifractal) campionato nello spazio continuo della topologia.
* **Livello del Mare e Quantizzazione (`ocean.rs`, `quantize.rs`):** Ricerca del livello del mare tramite quantile sull'area cumulativa $\sum A_i$ per rispettare esattamente il parametro `ocean_ratio` configurato in `elevation.yaml`. Supporto opzionale alla quantizzazione in fasce altimetriche discrete (`quantize.rs`) se richiesto dal ruleset di gioco.

### Stadio 4: Idrologia (`hydrology/`)

* **Risoluzione dei Minimi Locali (`cycles.rs`):** Esecuzione dell'algoritmo **Priority-Flood** sul grafo usando `BinaryHeap` con chiave `(OrderedFloat(elevation), CellId)` per garantire determinismo totale. Identificazione dei bacini endoreici reali (laghi) rispetto alle depressioni spurie.
* **Drenaggio e Portata (`flow.rs`, `chain.rs`):** Calcolo della direzione di massima pendenza $(h_i - h_j) / d_{ij}$ per ogni cella emersa, ordinamento topologico a monte-valle e accumulo della portata idrica pesato per l'area $A_i$ e le precipitazioni locali. Estrazione delle catene fluviali principali (`chain.rs`) con ordine di Strahler.
* **Erosione e Carving (`carve.rs`, `smooth.rs`):** Incisione delle valli fluviali proporzionale alla portata e alla pendenza (*stream power law*) e smussamento controllato dei profili longitudinali.

### Stadio 5: Clima e Circolazione (`climate/`)

* **Stagionalità e Insolazione (`season.rs`):** Calcolo della radiazione solare media e dell'escursione stagionale in funzione della latitudine intrinseca $\phi_i$ e dell'inclinazione assiale configurata.
* **Venti e Correnti Oceaniche (`wind.rs`, `current.rs`):** Generazione delle fasce dei venti planetari (alisei, venti occidentali, venti polari) lungo $(\vec{e}_{\text{east}}, \vec{e}_{\text{north}})$ modulati dai gradienti termici terra-mare. Simulazione della circolazione oceanica superficiale (`current.rs`) sulle celle sommerse con deviazione lungo i margini continentali (correnti calde/fredde costiere).
* **Temperatura e Umidità (`temperature.rs`, `humidity.rs`):** Calcolo della temperatura cella per cella (latitudine, *lapse rate* altimetrico, mitigazione oceanica e correnti). Avvezione dell'umidità lungo gli archi orientati pesata per il flusso attraverso il lato condiviso $l_{ij}$, evaporazione sugli oceani/laghi e precipitazione orografica sui versanti sopravento.

### Stadio 6: Biomi e Regioni Geografiche (`biome.rs`, `region.rs`)

* **Classificazione Biomi (`biome.rs`):** Mappatura deterministica basata su temperatura, precipitazioni, altitudine, salinità/profondità marina e presenza di fiumi/laghi secondo le regole in `config/worldgen/biomes.yaml`.
* **Segmentazione in Regioni (`region.rs`):** Raggruppamento tramite flood-fill su grafo di masse continentali, oceani, catene montuose, bacini idrografici e macro-aree di bioma, assegnando a ciascuna regione un `RegionId`, l'area totale e i metadati topologici.

### Stadio 7: Posizionamento di Risorse, Fauna e Siti (`placement.rs`, `resource.rs`, `site.rs`)

* **Distribuzione Risorse e Fauna (`resource.rs`, `placement.rs`):** Campionamento spaziale vincolato (es. *Poisson-disk* su distanza geodetica del grafo) per depositare materiali strategici, risorse naturali e specie animali secondo i pesi e i prerequisiti di bioma/elevazione/tettonica definiti in `config/worldgen/resources/*.yaml`.
* **Rovine e Siti (`site.rs`):** Identificazione di punti di interesse (rovine antiche, meraviglie naturali, punti di spawn bilanciati per le civiltà) ottimizzando funzioni di utilità (accesso all'acqua dolce, varietà di biomi nel raggio di $R$ unità metriche, distanza minima tra giocatori).

## 5. Fonti Algoritmiche e Vincoli di Licenza

Nella scrittura dei moduli Rust, rispettare rigorosamente la seguente separazione legale:

* **`Mindwerks/worldengine` (Licenza MIT):** Utilizzabile come riferimento diretto per il porting in Rust (conservando l'intestazione di copyright MIT nei file derivati) per:
  * *Priority-Flood* e *flow accumulation* (`hydrology/`).
  * Modello di diffusione dell'umidità e ombra pluviometrica (`climate/humidity.rs`).
  * Matrici di classificazione dei biomi (`biome.rs`).
* **`Mindwerks/plate-tectonics` (Licenza LGPL-3.0):** **Divieto assoluto di copia o traduzione diretta del codice sorgente C++**, poiché il linking statico in Rust propagherebbe la licenza LGPL-3.0 all'intero eseguibile. L'intero modulo `tectonics/` deve essere implementato *clean-room* a partire dalla letteratura pubblica (tesi di Jesper Viitanen, *Plate Tectonics Simulation*) progettando direttamente gli operatori sul `WorldGraph`.
* **Triangolazione (`delaunator` - Licenza ISC):** Utilizzabile liberamente per la costruzione delle mesh `Voronoi*` su piano, toro, anello e sfera proiettata.

## 6. Sfide Tecniche, Invarianti e Standard di Codice

### Problemi Critici da Prevenire

1. **Singolarità Topologiche e Valenza Variabile:**
   * Nella `GoldbergSphere` esistono 12 pentagoni (5 vicini) accanto agli esagoni (6 vicini); nella `QuadSphere` esistono 8 vertici a valenza 3; nei mondi finiti (`Planar*`, `RingHex`, `VoronoiPlane`, `VoronoiRing`) i nodi perimetrali hanno vicini mancanti; nelle tassellazioni `Voronoi*` ogni cella può avere valenza arbitraria ($k \in [4, 9]$) e aree eterogenee.
   * *Regola:* Nessun algoritmo deve assumere un grado fisso o aree uguali. Tutti gli operatori di diffusione, avvezione ed erosione devono essere formulati come bilancio a Volumi Finiti pesato per $l_{ij} / A_i$.

2. **Degenerazione dei Circocentri in Mesh Perturbate/Voronoi:**
   * Se due vertici di Delaunay sono quasi allineati, il circocentro può cadere molto lontano dal triangolo, generando lati duali invertiti o di lunghezza nulla ($l_{ij} \le 0$).
   * *Regola:* Imporre sempre il clamp $\text{jitter} \in [0.0, 0.45]$ sulle griglie perturbate, usare esclusivamente *Poisson Disk Sampling* + rilassamento di Lloyd sulle topologie `Voronoi*`, e verificare negli invarianti che ogni semi-arco abbia `edge_shared_length > 1e-6` e che i poligoni duali siano strettamente convessi e privi di auto-intersezioni.

3. **Cuciture Periodiche (`TorusHex`, `RingHex`, `VoronoiTorus`, `VoronoiRing`):**
   * Non calcolare mai distanze o gradienti sottraendo direttamente `cell_position[j] - cell_position[i]`. Usare sempre `edge_distance[e]` e i versori tangenti pre-calcolati in fase di costruzione del grafo.
   * Per il noise procedurale su `TorusHex` e `VoronoiTorus`, campionare in $\mathbb{R}^4$ mappando $(u, v) \mapsto (\cos(\pi u), \sin(\pi u), \cos(\pi v), \sin(\pi v))$ per garantire continuità $C^\infty$ senza cuciture.

4. **Determinismo con Parallelismo (`rayon`):**
   * Se si usa `rayon` per accelerare il calcolo per-cella (es. noise, temperatura, lookup biomi), usare esclusivamente `par_iter().enumerate()` scrivendo su slice pre-allocate o raccogliendo in un `Vec` ordinato per `CellId`. Vietato l'uso di `HashMap`/`HashSet` (usare `BTreeMap`/`BTreeSet` o `Vec` indicizzati) e vietato mutare un RNG condiviso tra thread (derivare un sub-seed deterministico per cella o chunk tramite hash del `seed` globale e `CellId`).

5. **Calibrazione Indipendente dalla Risoluzione (`max_cells`):**
   * Tutti i raggi di influenza (larghezza delle catene montuose, raggio di mitigazione costiera, distanza minima tra siti/risorse) devono essere espressi in frazioni del raggio planetario o multipli della distanza media tra celle $\bar{d} = \frac{1}{|E|}\sum d_{ij}$, mai come numero fisso di passaggi BFS.

6. **Convenzioni del Repository `CivGame`:**
   * Rispettare le regole di `native/clippy.toml` e `native/rustfmt.toml`.
   * Documentare tutti gli item pubblici (`///` e `//!`) per superare lo script di CI `scripts/check-doc-comments.sh`.

## 7. Architettura del Workspace e Integrazione con `CivGame`

Per consentire sia lo sviluppo integrato in `CivGame` sia l'estrazione immediata come libreria standalone riutilizzabile in altri progetti:

1. **Zero Dipendenze da Engine in `civ_worldgen`:** Il crate non deve dipendere né da `godot` né da `civ_sim` o `civ_net`.
2. **Disaccoppiamento delle Configurazioni:** Spostare o condividere le struct di configurazione YAML (`WorldgenConfig` e sotto-configurazioni) dentro `civ_worldgen` (oppure in un micro-crate `civ_worldgen_config`), facendo sì che `civ_core` importi i tipi del mondo generato da `civ_worldgen` invece del contrario.
3. **Layer di Binding (`civ_gdext`) e Validazione (`civ_headless`):**
   * `civ_gdext` espone `PlanetBuilder` e `WorldGraph` (incluse le mesh `dual_vertices` / `cell_polygon_vertices` già ordinate in senso antiorario) ai nodi Godot (`planet_view.gd`, `cell_info_panel.gd`).
   * `civ_headless` mantiene i test di regressione (`golden_determinism.rs`, `worldgen_performance.rs`) eseguibili su tutte le topologie.

## 8. Piano Operativo a Checklist

### Fase 0: Isolamento Crate e Configurazione Data-Driven

* [ ] Verificare le dipendenze in `native/crates/civ_worldgen/Cargo.toml` rimuovendo ogni accoppiamento con Godot o logiche di gameplay (aggiungere `delaunator` per le topologie Voronoi).
* [ ] Consolidare `WorldgenConfig` e i parser YAML (`serde` / `serde_yaml`) affinché carichino senza errori tutti i file in `config/worldgen/`.
* [ ] Aggiungere `doc-comments` completi su moduli e struct pubbliche (`scripts/check-doc-comments.sh`).

### Fase 1: Grafo Metrico (`WorldGraph`) e Topologie (Regolari, Jittered, Voronoi)

* [ ] Implementare le strutture SoA/CSR di `WorldGraph` e l'enum `Tessellation` completo.
* [ ] Implementare il supporto al parametro `jitter: f32` (con clamp in `[0.0, 0.45]`) ed estrazione duale tramite circocentri.
* [ ] Implementare `GoldbergSphere` (suddivisione icosaedrica + duale di Voronoi + ordinamento antiorario dei vertici poligonali + allineamento polare).
* [ ] Implementare `QuadSphere` (cubo sferico equi-angolare).
* [ ] Implementare `PlanarHex`, `PlanarSquare`, `TorusHex` e `RingHex` (con flag `cell_is_boundary` e wrapping periodico).
* [ ] Implementare il campionamento *Poisson Disk* / *Fibonacci lattice* e la triangolazione `delaunator` (con proiezione stereografica su sfera e replica periodica su toro/anello) per `VoronoiSphere`, `VoronoiPlane`, `VoronoiTorus` e `VoronoiRing`.
* [ ] Implementare il rilassamento di Lloyd (`graph/relax.rs`) e l'ordinamento spaziale Z-order (`graph/ordering.rs`).
* [ ] **Test Invarianti Topologici:** Verificare su tutte e 10 le varianti di `Tessellation` (inclusi test con `jitter = 0.0` e `jitter = 0.4`):
  * Simmetria degli archi (`edge_twin[edge_twin[e]] == e`).
  * Positività stretta di `cell_area`, `edge_distance`, `edge_shared_length` (nessun poligono degenerato o auto-intersecante).
  * Ortogonalità e norma unitaria della base tangente $(\vec{n}_i, \vec{e}_{\text{east}}, \vec{e}_{\text{north}})$.
  * Assenza di salti metrici sulle cuciture periodiche di `TorusHex`, `RingHex`, `VoronoiTorus` e `VoronoiRing`.
  * Caratteristica di Eulero ($\chi = 2$ per sfere, $\chi = 0$ per tori/anelli, $\chi = 1$ per piani).

### Fase 2: Tettonica ed Elevazione

* [ ] Implementare `tectonics/partition.rs` (crescita placche pesata con noise continuo sulla topologia).
* [ ] Implementare il campo di velocità tangenziale per placca (quaternioni per sfere, vettori tangenti per piani/tori/anelli).
* [ ] Implementare `tectonics/boundaries.rs` e `tectonics/uplift.rs` (convergenza, subduzione, rift, trascorrenza e decadimento geodetico).
* [ ] Implementare `elevation/` (`field.rs`, `ocean.rs` con quantile d'area, `detail.rs` con noise 4D su toro, `quantize.rs`).

### Fase 3: Idrologia

* [ ] Implementare `hydrology/cycles.rs` (*Priority-Flood* deterministico con tie-breaker su `CellId`).
* [ ] Implementare `hydrology/flow.rs` e `hydrology/chain.rs` (accumulo portata pesato per $A_i$, estrazione fiumi e laghi).
* [ ] Implementare `hydrology/carve.rs` e `hydrology/smooth.rs` (erosione fluviale e carving dell'alveo).

### Fase 4: Clima, Correnti e Biomi

* [ ] Implementare `climate/season.rs` e `climate/wind.rs` (insolazione da $\phi_i$ e vettori vento nella base tangente locale).
* [ ] Implementare `climate/current.rs` (correnti oceaniche superficiali e deflessione costiera).
* [ ] Implementare `climate/temperature.rs` e `climate/humidity.rs` (avvezione lungo gli archi pesata per $l_{ij}$ e ombra pluviometrica).
* [ ] Implementare `biome.rs` e `region.rs` (assegnazione biomi e segmentazione regioni geografiche).

### Fase 5: Risorse, Fauna, Siti e Validazione

* [ ] Implementare `placement.rs`, `resource.rs` e `site.rs` (materiali, fauna, rovine e punti di spawn bilanciati).
* [ ] Implementare un exporter di debug standalone (es. `.glb` / `.obj` con vertex colors per ispezionare placche, elevazione, fiumi, venti e biomi su ogni topologia).
* [ ] Aggiornare `civ_headless` con test di determinismo *golden hash* e benchmark di performance (`worldgen_performance.rs`) su tutte e 10 le tessellazioni.
* [ ] Aggiornare `civ_gdext` per selezionare la `Tessellation` e il `jitter` direttamente dalla UI di Godot (`generation_controls.gd`).
