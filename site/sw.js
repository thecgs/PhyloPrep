const CACHE_NAME = "phyloprep-web-v112";
const APP_SHELL = [
  "./",
  "./index.html",
  "./tutorial.html",
  "./styles.css",
  "./tutorial.css",
  "./app.js",
  "./examples.js",
  "./tutorial.js",
  "./browser-inputs.js",
  "./browser-downloads.js",
  "./browser-results.js",
  "./browser-save.js",
  "./browser-hash.js",
  "./browser-reuse.js",
  "./orthogroup-defaults.js",
  "./pyodide-worker.js",
  "./browser-disk-fs.js",
  "./alignment-worker.js",
  "./manifest.webmanifest",
  "./icon.svg",
  "./examples/demo-cds.fasta",
  "./examples/demo-supergene.fasta",
  "./examples/raw-mitochondrial-loci/ATP6.fasta",
  "./examples/raw-mitochondrial-loci/ATP8.fasta",
  "./examples/raw-mitochondrial-loci/COX1.fasta",
  "./examples/raw-mitochondrial-loci/COX2.fasta",
  "./examples/raw-mitochondrial-loci/COX3.fasta",
  "./examples/raw-mitochondrial-loci/CYTB.fasta",
  "./examples/raw-mitochondrial-loci/ND1.fasta",
  "./examples/raw-mitochondrial-loci/ND2.fasta",
  "./examples/raw-mitochondrial-loci/ND3.fasta",
  "./examples/raw-mitochondrial-loci/ND4.fasta",
  "./examples/raw-mitochondrial-loci/ND4L.fasta",
  "./examples/raw-mitochondrial-loci/ND5.fasta",
  "./examples/raw-mitochondrial-loci/ND6.fasta",
  "./examples/aligned-mitochondrial-loci/ATP6.fasta",
  "./examples/aligned-mitochondrial-loci/ATP8.fasta",
  "./examples/aligned-mitochondrial-loci/COX1.fasta",
  "./examples/aligned-mitochondrial-loci/COX2.fasta",
  "./examples/aligned-mitochondrial-loci/COX3.fasta",
  "./examples/aligned-mitochondrial-loci/CYTB.fasta",
  "./examples/aligned-mitochondrial-loci/ND1.fasta",
  "./examples/aligned-mitochondrial-loci/ND2.fasta",
  "./examples/aligned-mitochondrial-loci/ND3.fasta",
  "./examples/aligned-mitochondrial-loci/ND4.fasta",
  "./examples/aligned-mitochondrial-loci/ND4L.fasta",
  "./examples/aligned-mitochondrial-loci/ND5.fasta",
  "./examples/aligned-mitochondrial-loci/ND6.fasta",
  "./examples/demo-map.tsv",
  "./examples/demo-protein.aln.fasta",
  "./examples/demo.Orthogroups.tsv",
  "./examples/demo.axt",
  "./examples/demo.nex",
  "./examples/demo.oma.txt",
  "./examples/demo.orthomcl.txt",
  "./examples/demo.phy",
  "./examples/demo.proteinortho.tsv",
  "./examples/demo.sonicparanoid.tsv",
  "./examples/demo.tnt",
  "./examples/demo_part_iqtree.txt",
  "./examples/orthogroup-sequences/Danio_rerio.fasta",
  "./examples/orthogroup-sequences/Gallus_gallus.fasta",
  "./examples/orthogroup-sequences/Homo_sapiens.fasta",
  "./examples/orthogroup-sequences/Mus_musculus.fasta",
  "./examples/orthogroup-sequences/Xenopus_tropicalis.fasta",
];
const PYODIDE_PREFIXES = [
  "https://cdn.jsdelivr.net/pyodide/v0.27.2/full/",
  "https://fastly.jsdelivr.net/pyodide/v0.27.2/full/",
];

self.addEventListener("install", (event) => {
  event.waitUntil(caches.open(CACHE_NAME).then((cache) => cache.addAll(APP_SHELL)).then(() => self.skipWaiting()));
});

self.addEventListener("activate", (event) => {
  event.waitUntil(caches.keys().then((keys) => Promise.all(keys.filter((key) => key.startsWith("phyloprep-web-") && key !== CACHE_NAME).map((key) => caches.delete(key)))).then(() => self.clients.claim()));
});

self.addEventListener("fetch", (event) => {
  if (event.request.method !== "GET") return;
  const url = new URL(event.request.url);
  const cacheable = url.origin === self.location.origin || PYODIDE_PREFIXES.some(prefix => url.href.startsWith(prefix));
  if (!cacheable) return;
  if (event.request.cache === "no-store") {
    event.respondWith(fetch(event.request));
    return;
  }
  const refresh = event.request.cache === "no-cache" || url.pathname.endsWith("/engine/manifest.json");
  const network = () => fetch(event.request).then(async response => {
    if (response.ok || response.type === "opaque") {
      const cache = await caches.open(CACHE_NAME);
      await cache.put(event.request, response.clone());
    }
    return response;
  });
  event.respondWith((async () => {
    const cached = await caches.match(event.request);
    if (refresh) {
      try {
        const response = await network();
        if (response.ok || !cached) return response;
      } catch (error) { if (!cached) throw error; }
      return cached;
    }
    if (cached) return cached;
    return network();
  })());
});
