/**************************************************************************
 * PORTFOLIO KALTIM — Skrip Google Earth Engine (Code Editor, JavaScript)
 * Untuk Karya 2 (hot spot heksagon) dan Karya 3 (indikator per kabupaten)
 *
 * HEMAT KUOTA:
 *   - Skrip ini TIDAK menampilkan peta (SHOW_MAP = false).
 *   - Semua hasil diekspor ke Google Drive. Tidak perlu mengunduh apa pun.
 *   - Setelah klik "Run", buka tab "Tasks" (kanan atas) lalu klik "RUN"
 *     pada setiap task ekspor. Tab browser boleh ditutup setelahnya;
 *     proses tetap berjalan di server Google.
 *
 * KELUARAN (folder Drive: portfolio_kaltim):
 *   1. hex25_kaltim       (GeoJSON + CSV)  -> Karya 2, heksagon 25 km2
 *   2. hex100_kaltim      (GeoJSON + CSV)  -> Karya 2, uji sensitivitas 100 km2
 *   3. kab_annual_kaltim  (CSV)            -> Karya 3, kehilangan tutupan per kabupaten per tahun
 *   4. kab_fire_monthly   (CSV)            -> Karya 3, titik api per kabupaten per bulan
 *   5. kab_boundary       (GeoJSON)        -> peta kabupaten di R
 *
 * Tanda [CEK] = baris yang harus kamu cocokkan dengan katalog Earth Engine.
 **************************************************************************/


/* =========================================================================
 * 0. PENGATURAN — ubah di sini saja
 * ========================================================================= */

// Global Forest Change v1.13 (2001–2025), sudah dicek di katalog 27 Nov 2026.
var GFC_ID = 'UMD/hansen/global_forest_change_2025_v1_13';
var FIRST_YEAR = 2001;
var LAST_YEAR  = 2025;            // tahun terakhir lossyear di versi GFC di atas

var TREECOVER_THRESHOLD = 30;     // % tutupan tajuk tahun 2000 yang dianggap "hutan/pohon"
var FIRE_CONFIDENCE     = 50;     // ambang confidence FIRMS (0–100); 50 = sedang ke atas
var HEX_AREA_KM2        = 25;     // ukuran heksagon utama
var HEX_AREA_KM2_SENS   = 100;    // ukuran heksagon uji sensitivitas

var DRIVE_FOLDER = 'portfolio_kaltim';
var SHOW_MAP = false;             // biarkan false saat kuota terbatas

// Proyeksi meter untuk membuat grid. Kaltim berada di zona UTM 50.
var GRID_PROJ = ee.Projection('EPSG:32750');


/* =========================================================================
 * 1. BATAS WILAYAH
 * ========================================================================= */

// geoBoundaries v6 ADM2 (katalog resmi Earth Engine).
// Dipakai karena FAO GAUL 2015 belum memisahkan Mahakam Ulu dan masih memuat
// kabupaten Kalimantan Utara. Di geoBoundaries, Mahakam Ulu bernama "Mahakam Hulu".
var KALTIM_NAMES = ['Berau', 'Kota Balikpapan', 'Kota Bontang', 'Kota Samarinda',
                    'Kutai Barat', 'Kutai Kartanegara', 'Kutai Timur', 'Mahakam Hulu',
                    'Paser', 'Penajam Paser Utara'];

var kab = ee.FeatureCollection('WM/geoLab/geoBoundaries/600/ADM2')
            .filter(ee.Filter.eq('shapeGroup', 'IDN'))
            .filter(ee.Filter.inList('shapeName', KALTIM_NAMES));

// Rapikan atribut: simpan nama dan kode saja, lalu hitung luas wilayah (ha).
kab = kab.map(function (f) {
  return ee.Feature(f.geometry(), {
    kab_name: f.get('shapeName'),
    kab_code: f.get('shapeID'),
    kab_area_ha: f.geometry().area(100).divide(1e4)
  });
});

var aoi = kab.geometry().dissolve(100);

// Cek cepat di Console (teks saja, hemat kuota).
print('Jumlah kabupaten/kota:', kab.size());
print('Nama kabupaten/kota:', kab.aggregate_array('kab_name'));
print('Luas AOI (km2):', aoi.area(100).divide(1e6));


/* =========================================================================
 * 2. DATA
 * ========================================================================= */

// Hutan/pohon tahun 2000 dan tahun kehilangan.
var gfc        = ee.Image(GFC_ID);
var treecover  = gfc.select('treecover2000');
var lossyear   = gfc.select('lossyear');          // 1 = 2001, ..., 25 = 2025
var datamask   = gfc.select('datamask').eq(1);    // 1 = daratan
var forest2000 = treecover.gte(TREECOVER_THRESHOLD).and(datamask);

// Hutan primer basah tropis (kondisi 2001). [CEK] nama koleksi dan band.
var primary = ee.ImageCollection('UMD/GLAD/PRIMARY_HUMID_TROPICAL_FORESTS/v1')
                .mosaic()
                .select('Primary_HT_forests')
                .unmask(0).gt(0);

// Kawasan lindung (WDPA), tanpa yang berstatus "Proposed". [CEK] ID koleksi.
var wdpa = ee.FeatureCollection('WCMC/WDPA/current/polygons')
             .filter(ee.Filter.eq('ISO3', 'IDN'))
             .filter(ee.Filter.neq('STATUS', 'Proposed'))
             .filterBounds(aoi);
var paMask = wdpa.map(function (f) { return f.set('one', 1); })
                 .reduceToImage(['one'], ee.Reducer.first())
                 .unmask(0).gt(0);

// Masker AOI (untuk menghitung porsi heksagon tepi yang masuk Kaltim).
var aoiMask = ee.Image(0).byte().paint(kab, 1).gt(0);

// Luas tiap piksel dalam hektar.
var pxHa = ee.Image.pixelArea().divide(1e4);

print('Jumlah kawasan lindung (WDPA) di AOI:', wdpa.size());


/* =========================================================================
 * 3. IMAGE MULTI-BAND YANG AKAN DIRINGKAS
 * ========================================================================= */

// 3a. Kehilangan tutupan pohon per tahun (ha), satu band per tahun.
var lossBands = [];
var lossPrimBands = [];
for (var y = FIRST_YEAR; y <= LAST_YEAR; y++) {
  var code = y - 2000;
  var lossThisYear = forest2000.and(lossyear.eq(code));
  lossBands.push(lossThisYear.multiply(pxHa).rename('loss_' + y));
  lossPrimBands.push(lossThisYear.and(primary).multiply(pxHa).rename('lossprim_' + y));
}
var lossImg     = ee.Image.cat(lossBands);
var lossPrimImg = ee.Image.cat(lossPrimBands);

// 3b. Atribut statis per unit (ha).
var anyLoss = forest2000.and(lossyear.gte(1)).and(lossyear.lte(LAST_YEAR - 2000));
var staticImg = ee.Image.cat([
  datamask.and(aoiMask).multiply(pxHa).rename('land_ha'),          // daratan di dalam Kaltim
  forest2000.and(aoiMask).multiply(pxHa).rename('tc2000_ha'),      // tutupan pohon 2000
  primary.and(datamask).and(aoiMask).multiply(pxHa).rename('primary_ha'),
  paMask.and(datamask).and(aoiMask).multiply(pxHa).rename('pa_ha'),
  anyLoss.and(primary).and(aoiMask).multiply(pxHa).rename('loss_in_primary_total_ha'),
  anyLoss.and(paMask).and(aoiMask).multiply(pxHa).rename('loss_in_pa_total_ha'),
  anyLoss.and(paMask.not()).and(aoiMask).multiply(pxHa).rename('loss_outside_pa_total_ha')
]);


/* =========================================================================
 * 4. GRID HEKSAGON (dibuat di server, flat-top, dalam meter)
 * ========================================================================= */

function makeHexGrid(region, areaKm2) {
  // Sisi heksagon beraturan dari luasnya: A = (3*sqrt(3)/2) * s^2
  var s  = Math.sqrt((2 * areaKm2 * 1e6) / (3 * Math.sqrt(3)));   // meter
  var dx = 1.5 * s;                 // jarak antarkolom
  var dy = Math.sqrt(3) * s;        // jarak antarbaris

  // Batas AOI dalam proyeksi meter.
  var ring = ee.List(region.bounds(100, GRID_PROJ)
                     .transform(GRID_PROJ, 100)
                     .coordinates().get(0));
  var xs = ring.map(function (c) { return ee.List(c).get(0); });
  var ys = ring.map(function (c) { return ee.List(c).get(1); });
  var xmin = ee.Number(xs.reduce(ee.Reducer.min())).subtract(s);
  var xmax = ee.Number(xs.reduce(ee.Reducer.max())).add(s);
  var ymin = ee.Number(ys.reduce(ee.Reducer.min())).subtract(dy);
  var ymax = ee.Number(ys.reduce(ee.Reducer.max())).add(dy);

  var nCols = xmax.subtract(xmin).divide(dx).ceil();
  var nRows = ymax.subtract(ymin).divide(dy).ceil();

  var cells = ee.List.sequence(0, nCols).map(function (i) {
    i = ee.Number(i);
    var cx = xmin.add(i.multiply(dx));
    var offset = i.mod(2).multiply(dy / 2);       // kolom ganjil digeser setengah baris
    return ee.List.sequence(0, nRows).map(function (j) {
      j = ee.Number(j);
      var cy = ymin.add(j.multiply(dy)).add(offset);
      var verts = ee.List.sequence(0, 5).map(function (k) {
        var ang = ee.Number(k).multiply(Math.PI / 3);
        return ee.List([cx.add(ang.cos().multiply(s)),
                        cy.add(ang.sin().multiply(s))]);
      });
      var poly = ee.Geometry.Polygon(ee.List([verts]), GRID_PROJ, false);
      return ee.Feature(poly, {
        hex_id: i.multiply(100000).add(j),
        col: i,
        row: j,
        hex_area_km2: areaKm2
      });
    });
  }).flatten();

  return ee.FeatureCollection(cells).filterBounds(region);
}

var hex25  = makeHexGrid(aoi, HEX_AREA_KM2);
var hex100 = makeHexGrid(aoi, HEX_AREA_KM2_SENS);

print('Jumlah heksagon 25 km2:', hex25.size());
print('Jumlah heksagon 100 km2:', hex100.size());


/* =========================================================================
 * 5. RINGKASAN PER HEKSAGON (Karya 2)
 * ========================================================================= */

var hexImg = staticImg.addBands(lossImg);

function summariseHex(grid) {
  var out = hexImg.reduceRegions({
    collection: grid,
    reducer: ee.Reducer.sum(),
    scale: 30,
    tileScale: 8              // naikkan ke 16 jika muncul error memori/timeout
  });
  // Porsi luas yang masuk Kaltim, kawasan lindung, dan hutan primer.
  return out.map(function (f) {
    var hexHa = ee.Number(f.get('hex_area_km2')).multiply(100);
    var land  = ee.Number(f.get('land_ha'));
    var safeLand = land.max(1);   // hindari bagi nol
    return f.set({
      frac_in_kaltim: land.divide(hexHa),
      pct_pa:      ee.Number(f.get('pa_ha')).divide(safeLand).multiply(100),
      pct_primary: ee.Number(f.get('primary_ha')).divide(safeLand).multiply(100)
    });
  });
}

var hex25Stats  = summariseHex(hex25);
var hex100Stats = summariseHex(hex100);


/* =========================================================================
 * 6. RINGKASAN PER KABUPATEN (Karya 3)
 * ========================================================================= */

// 6a. Kehilangan tutupan per tahun, total dan di hutan primer (format lebar).
var kabImg = staticImg.addBands(lossImg).addBands(lossPrimImg);
var kabAnnual = kabImg.reduceRegions({
  collection: kab,
  reducer: ee.Reducer.sum(),
  scale: 30,
  tileScale: 8
});

// 6b. Titik api FIRMS per kabupaten per bulan (format panjang).
// [CEK] ID koleksi 'FIRMS' dan band 'confidence'.
// Catatan: angka = jumlah deteksi piksel api ~1 km per hari, BUKAN jumlah kejadian kebakaran.
var firms = ee.ImageCollection('FIRMS').select('confidence');
var zeroImg = ee.Image(0).rename('fire');
var nMonths = (LAST_YEAR - FIRST_YEAR + 1) * 12;

var fireMonthly = ee.FeatureCollection(
  ee.List.sequence(0, nMonths - 1).map(function (m) {
    var start = ee.Date.fromYMD(FIRST_YEAR, 1, 1).advance(m, 'month');
    var end   = start.advance(1, 'month');
    var detections = firms.filterDate(start, end).map(function (img) {
      return img.gte(FIRE_CONFIDENCE).unmask(0).rename('fire');
    });
    // Gabung dengan citra nol agar bulan tanpa data tidak error.
    var monthSum = ee.ImageCollection([zeroImg]).merge(detections).sum().rename('fire');
    var perKab = monthSum.reduceRegions({
      collection: kab,
      reducer: ee.Reducer.sum(),
      scale: 1000
    });
    return perKab.map(function (f) {
      return ee.Feature(null, {
        kab_name: f.get('kab_name'),
        kab_code: f.get('kab_code'),
        year:  start.get('year'),
        month: start.get('month'),
        fire_detections: f.get('sum')
      });
    });
  })
).flatten();


/* =========================================================================
 * 7. EKSPOR KE GOOGLE DRIVE
 *    Setelah Run: tab Tasks -> klik RUN pada setiap task.
 * ========================================================================= */

// Karya 2 — heksagon 25 km2
Export.table.toDrive({
  collection: hex25Stats,
  description: 'hex25_kaltim_geojson',
  folder: DRIVE_FOLDER,
  fileNamePrefix: 'hex25_kaltim',
  fileFormat: 'GeoJSON'
});
Export.table.toDrive({
  collection: hex25Stats.map(function (f) { return f.setGeometry(null); }),  // CSV ringan, tanpa geometri
  description: 'hex25_kaltim_csv',
  folder: DRIVE_FOLDER,
  fileNamePrefix: 'hex25_kaltim',
  fileFormat: 'CSV'
});

// Karya 2 — uji sensitivitas 100 km2
Export.table.toDrive({
  collection: hex100Stats,
  description: 'hex100_kaltim_geojson',
  folder: DRIVE_FOLDER,
  fileNamePrefix: 'hex100_kaltim',
  fileFormat: 'GeoJSON'
});
Export.table.toDrive({
  collection: hex100Stats.map(function (f) { return f.setGeometry(null); }),
  description: 'hex100_kaltim_csv',
  folder: DRIVE_FOLDER,
  fileNamePrefix: 'hex100_kaltim',
  fileFormat: 'CSV'
});

// Karya 3 — kehilangan tutupan per kabupaten per tahun
Export.table.toDrive({
  collection: kabAnnual.map(function (f) { return f.setGeometry(null); }),
  description: 'kab_annual_kaltim',
  folder: DRIVE_FOLDER,
  fileNamePrefix: 'kab_annual_kaltim',
  fileFormat: 'CSV'
});

// Karya 3 — titik api per kabupaten per bulan
Export.table.toDrive({
  collection: fireMonthly,
  description: 'kab_fire_monthly',
  folder: DRIVE_FOLDER,
  fileNamePrefix: 'kab_fire_monthly',
  fileFormat: 'CSV',
  selectors: ['kab_name', 'kab_code', 'year', 'month', 'fire_detections']
});

// Batas kabupaten untuk peta di R
Export.table.toDrive({
  collection: kab,
  description: 'kab_boundary',
  folder: DRIVE_FOLDER,
  fileNamePrefix: 'kab_boundary',
  fileFormat: 'GeoJSON'
});


/* =========================================================================
 * 8. (OPSIONAL) PETA CEK — hanya saat jaringan bagus
 * ========================================================================= */
if (SHOW_MAP) {
  Map.centerObject(aoi, 7);
  Map.addLayer(kab.style({color: '000000', fillColor: '00000000', width: 1}), {}, 'Kabupaten');
  Map.addLayer(lossyear.updateMask(forest2000.and(lossyear.gt(0))).clip(aoi),
               {min: 1, max: LAST_YEAR - 2000, palette: ['yellow', 'red']},
               'Tahun kehilangan', false);
  Map.addLayer(hex25.style({color: '3366cc', fillColor: '00000000', width: 0.5}), {}, 'Hex 25 km2', false);
}
