// =====================================================================
// Gandak flood, West Champaran (Bihar, India), 29 September 2026
// Sentinel-1 change detection + random forest + stratified validation
// Google Earth Engine Code Editor script
//
// HOW TO RUN: set STEP below, press Run, then start the task(s) in the Tasks tab.
//   STEP 1  build and export the 13-band radar stack (20 m)            -> asset
//   STEP 2  Sentinel-2 labels: export training points + label study    -> asset + Drive CSVs
//   STEP 3  train the random forest, export the chance-of-water map    -> asset
//   STEP 4  results: maps and tables (rules, dry-day test, masks,
//           cut-offs, cropland, people); also exported as a Drive CSV
//   STEP 5  read the maps at the 200 judged check points               -> Drive CSV for Colab
//           (first upload judge_points.csv as the table asset ASSET_JUDGE, lon/lat as X/Y)
//
// Earth Engine never overwrites an asset: to re-run a step, give its asset a new name below.
// Heavy work is always exported (batch tasks have no time limit); interactive prints read assets.
// =====================================================================
var STEP = 4;

// ---------------- Settings ----------------
var PROJECT        = 'projects/remotesensing-481720/assets/';
var ASSET_STACK    = PROJECT + 'gandak_stack_v2';     // STEP 1 output
var ASSET_SAMPLES  = PROJECT + 'gandak_samples_v4';   // STEP 2 output
var ASSET_CHANCE   = PROJECT + 'gandak_chance_v1';    // STEP 3 output
var ASSET_ORIGINAL = PROJECT + 'gandak_result';       // original project map (optional)
var ASSET_JUDGE    = PROJECT + 'judge_points'; // judge_points.csv uploaded as a table (STEP 5)
var USE_ORIGINAL   = true;
var DRIVE_FOLDER   = 'gandak_flood';

var BEFORE1 = '2026-09-05', BEFORE2 = '2026-09-17', FLOOD = '2026-09-29';   // orbit 19 passes
var ORBIT = 19, PASS = 'DESCENDING';
var RADIUS = 30;                          // despeckle: mean filter radius (m), averaged in power
var HIST_YEARS = [2018, 2025];            // z-score history (flood year excluded)
var HIST_DOY = [228, 300];                // ~16 Aug to ~27 Oct: same crop season
var Z_FLOOR = 0.7, Z_CUT = -2.5;          // robust spread floor (dB) and z threshold
var DROP = 4;                             // combined rule: drop of more than 4 dB
var DARK = -16;                           // 'already water before' mask (dB)
var S2_START = '2026-10-01', S2_END = '2026-10-04', CS_MIN = 0.6;   // labels: S2 + Cloud Score+
var MNDWI_CUT = 0, NDVI_CUT = 0.3, DRY_MNDWI = -0.1, DRY_BUFFER = 200;
var N_PER_CLASS = 1500, SEED = 1, TREES = 200;
var CUTOFF = 0.5, MIN_PATCH = 12;         // chance cut-off; remove patches < 12 px (~0.5 ha)
var FEATS = ['dVH', 'VH_flood', 'dVV', 'VV_flood', 'zVH', 'VH_before', 'VV_before', 'zVV'];
var SCALE = 20, CRS = 'EPSG:32645';       // Sentinel-1 GRD true resolution; UTM 45N

// ---------------- Study area: always the GAUL polygon (asset.geometry() can be a bounding box) ----------------
var aoi = ee.FeatureCollection('FAO/GAUL/2015/level2')
  .filter(ee.Filter.eq('ADM2_NAME', 'Pashchim Champaran')).geometry();
Map.centerObject(aoi, 9);
Map.setOptions('SATELLITE');
Map.addLayer(ee.Image().paint(aoi, 0, 2), {palette: ['yellow']}, 'District outline');

// ---------------- Helpers ----------------
function toPower(img) { return ee.Image(10).pow(img.divide(10)).rename(img.bandNames()); }  // keep band names
function toDb(img)    { return img.log10().multiply(10); }
function smooth(img)  { return toDb(toPower(img).focalMean(RADIUS, 'circle', 'meters')); }
function clean(img)   { return ee.Image(img).unmask(0, false); }        // no data -> 0, decided on purpose
function despeck(m, n) {
  return n ? m.and(m.selfMask().connectedPixelCount(25, true).gte(n).unmask(0, false)) : m;
}
function s1base() {
  return ee.ImageCollection('COPERNICUS/S1_GRD')
    .filterBounds(aoi)
    .filter(ee.Filter.eq('instrumentMode', 'IW'))
    .filter(ee.Filter.listContains('transmitterReceiverPolarisation', 'VV'))
    .filter(ee.Filter.listContains('transmitterReceiverPolarisation', 'VH'))
    .filter(ee.Filter.eq('orbitProperties_pass', PASS))
    .filter(ee.Filter.eq('relativeOrbitNumber_start', ORBIT))
    .select(['VV', 'VH']);
}
function oneDay(d) {
  var t = ee.Date(d);
  return s1base().filterDate(t, t.advance(1, 'day')).mosaic().clip(aoi);
}
function s2composite(start, end, csMin) {
  var cs = ee.ImageCollection('GOOGLE/CLOUD_SCORE_PLUS/V1/S2_HARMONIZED');
  return ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
    .filterBounds(aoi).filterDate(start, end)
    .linkCollection(cs, ['cs_cdf'])
    .map(function (img) { return img.updateMask(img.select('cs_cdf').gte(csMin)); })
    .median().clip(aoi);
}
function s2water(img, mCut, nCut) {
  return img.normalizedDifference(['B3', 'B11']).gt(mCut)      // MNDWI
    .and(img.normalizedDifference(['B8', 'B4']).lt(nCut));      // NDVI
}
function makeLabel(img, mCut, nCut, buf) {                     // 1 water, 0 dry, masked = no label
  var water = s2water(img, mCut, nCut);
  var near  = buf > 0 ? water.unmask(0, false).focalMax(buf, 'circle', 'meters') : ee.Image(0);
  var dry   = img.normalizedDifference(['B3', 'B11']).lt(DRY_MNDWI).and(near.not());
  var lab   = ee.Image(2).where(dry, 0).where(water, 1);        // built on a constant: no partial masks
  return lab.updateMask(lab.neq(2)).rename('label');
}
function sumAreas(dict, scale) {                                 // {name: 0/1 image} -> km2 per name
  var imgs = Object.keys(dict).map(function (k) { return clean(dict[k]).rename(k); });
  return ee.Image.cat(imgs).multiply(ee.Image.pixelArea()).divide(1e6)
    .reduceRegion({reducer: ee.Reducer.sum().unweighted(), geometry: aoi, scale: scale || SCALE,
                   maxPixels: 1e10, tileScale: 8});
}
function name(assetId) { return assetId.split('/').pop(); }

// =====================================================================
// STEP 1: radar stack (13 bands, 20 m)
// =====================================================================
if (STEP === 1) {
  var b1 = oneDay(BEFORE1), b2 = oneDay(BEFORE2), fl = oneDay(FLOOD);
  print('Orbit ' + ORBIT + ' dates, Sept 2026:', s1base().filterDate('2026-09-01', '2026-10-01')
    .aggregate_array('system:time_start').map(function (t) { return ee.Date(t).format('YYYY-MM-dd HH:mm'); }));

  var before = smooth(toDb(toPower(b1).add(toPower(b2)).divide(2)));   // mean of two dates, in power
  var flood  = smooth(fl);
  var dry    = smooth(b2);                                              // 17 Sept: no-flood control
  var dry5   = smooth(b1);

  var hist = s1base()
    .filter(ee.Filter.calendarRange(HIST_YEARS[0], HIST_YEARS[1], 'year'))
    .filter(ee.Filter.dayOfYear(HIST_DOY[0], HIST_DOY[1]))
    .map(function (img) { return smooth(img).copyProperties(img, ['system:time_start']); });
  print('History images:', hist.size());
  var pct = hist.reduce(ee.Reducer.percentile([25, 50, 75]));
  var zOf = function (img, b) {                                         // robust z-score per pixel
    var med = pct.select(b + '_p50');
    var sp  = pct.select(b + '_p75').subtract(pct.select(b + '_p25')).divide(1.349).max(Z_FLOOR);
    return img.select(b).subtract(med).divide(sp);
  };

  var stack = ee.Image.cat([
    before.select('VV').rename('VV_before'), before.select('VH').rename('VH_before'),
    flood.select('VV').rename('VV_flood'),   flood.select('VH').rename('VH_flood'),
    flood.select('VV').subtract(before.select('VV')).rename('dVV'),
    flood.select('VH').subtract(before.select('VH')).rename('dVH'),
    zOf(flood, 'VV').rename('zVV'), zOf(flood, 'VH').rename('zVH'),
    before.select('VV').gte(DARK).rename('land'),                       // 1 = not dark before
    zOf(dry, 'VV').rename('calm_z'),                                    // dry-day z (17 Sept)
    dry.select('VV').subtract(dry5.select('VV')).rename('calm_d'),      // dry-day drop (17 - 5 Sept)
    ee.Image('MERIT/Hydro/v1_0_1').select('hnd').unmask(0, false).rename('hand'),
    ee.Terrain.slope(ee.Image('USGS/SRTMGL1_003')).rename('slope')
  ]).toFloat().clip(aoi);

  Map.addLayer(stack.select('dVV'), {min: -8, max: 4, palette: ['red', 'white', 'green']}, 'Change VV (dB)');
  Export.image.toAsset({image: stack, description: name(ASSET_STACK), assetId: ASSET_STACK,
                        region: aoi, scale: SCALE, crs: CRS, maxPixels: 1e10});
  print('STEP 1: start "' + name(ASSET_STACK) + '" in the Tasks tab.');
}

// =====================================================================
// STEP 2: Sentinel-2 labels -> training points + label study
// =====================================================================
if (STEP === 2) {
  var S = ee.Image(ASSET_STACK);
  var s2 = s2composite(S2_START, S2_END, CS_MIN);
  var label = makeLabel(s2, MNDWI_CUT, NDVI_CUT, DRY_BUFFER);
  Map.addLayer(s2, {bands: ['B11', 'B8', 'B4'], min: 0, max: 4000}, 'S2 false colour (water dark blue)', false);
  Map.addLayer(label, {min: 0, max: 1, palette: ['d7a86e', '1565c0']}, 'Labels: brown dry, blue water');

  var samples = S.select(FEATS).addBands(label).addBands(ee.Image.pixelLonLat())
    .stratifiedSample({numPoints: N_PER_CLASS, classBand: 'label', region: aoi, scale: SCALE,
                       seed: SEED, geometries: true, dropNulls: true, tileScale: 16});
  Export.table.toAsset({collection: samples, description: name(ASSET_SAMPLES), assetId: ASSET_SAMPLES});
  Export.table.toDrive({collection: samples, description: name(ASSET_SAMPLES), folder: DRIVE_FOLDER,
                        fileFormat: 'CSV'});

  // Label study: how well do Sentinel-2 labels agree with the radar on the flood day?
  var radarWater = clean(S.select('VV_flood').lt(-16));
  var settings = [
    ['Default (MNDWI>0, NDVI<0.3, buffer 200 m)', MNDWI_CUT, NDVI_CUT, DRY_BUFFER],
    ['MNDWI > 0.2', 0.2, NDVI_CUT, DRY_BUFFER],
    ['NDVI < 0.2',  MNDWI_CUT, 0.2, DRY_BUFFER],
    ['NDVI < 0.5',  MNDWI_CUT, 0.5, DRY_BUFFER],
    ['Buffer 0 m',  MNDWI_CUT, NDVI_CUT, 0]
  ];
  var D = {};
  settings.forEach(function (s, i) {
    var lab = makeLabel(s2, s[1], s[2], s[3]);
    var w = clean(lab.eq(1)), d = clean(lab.eq(0));
    D['w' + i] = w; D['wr' + i] = w.and(radarWater); D['d' + i] = d; D['dr' + i] = d.and(radarWater);
  });
  var a = sumAreas(D, SCALE);
  var rows = ee.FeatureCollection(settings.map(function (s, i) {
    var w = ee.Number(a.get('w' + i)), d = ee.Number(a.get('d' + i));
    return ee.Feature(null, {setting: s[0], water_km2: w,
      water_agreed_by_radar_pct: ee.Number(a.get('wr' + i)).divide(w).multiply(100),
      dry_km2: d, dry_but_radar_water_pct: ee.Number(a.get('dr' + i)).divide(d).multiply(100)});
  }));
  Export.table.toDrive({collection: rows, description: 'gandak_label_study', folder: DRIVE_FOLDER,
    fileFormat: 'CSV', selectors: ['setting', 'water_km2', 'water_agreed_by_radar_pct', 'dry_km2',
                                   'dry_but_radar_water_pct']});
  print('STEP 2: start the three tasks (samples asset, samples CSV, label study CSV).');
}

// =====================================================================
// STEP 3: random forest -> chance-of-water map
// =====================================================================
if (STEP === 3) {
  var S = ee.Image(ASSET_STACK);
  var pts = ee.FeatureCollection(ASSET_SAMPLES);
  print('Training points per class:', pts.aggregate_histogram('label'));
  var rf = ee.Classifier.smileRandomForest({numberOfTrees: TREES, seed: SEED})
    .setOutputMode('PROBABILITY')
    .train({features: pts, classProperty: 'label', inputProperties: FEATS});
  var chance = S.select(FEATS).classify(rf).rename('chance').toFloat();
  Map.addLayer(chance, {min: 0, max: 1, palette: ['ffffff', '90caf9', '1565c0', '0d1b5e']}, 'Chance of water');
  Export.image.toAsset({image: chance, description: name(ASSET_CHANCE), assetId: ASSET_CHANCE,
                        region: aoi, scale: SCALE, crs: CRS, maxPixels: 1e10});
  print('STEP 3: start "' + name(ASSET_CHANCE) + '" in the Tasks tab.');
}

// =====================================================================
// STEP 4: results (all at 20 m, from saved assets)
// =====================================================================
if (STEP === 4) {
  var S = ee.Image(ASSET_STACK), chance = ee.Image(ASSET_CHANCE);
  var land = clean(S.select('land'));
  var dVV = S.select('dVV'), zVV = S.select('zVV'), cz = S.select('calm_z'), cd = S.select('calm_d');

  // Rule 1 (Long et al. 2014): limit = mean - k * SD of the change
  var st = dVV.reduceRegion({reducer: ee.Reducer.mean().combine(ee.Reducer.stdDev(), '', true),
                             geometry: aoi, scale: 100, maxPixels: 1e10, tileScale: 8});
  var mu = ee.Number(st.get('dVV_mean')), sd = ee.Number(st.get('dVV_stdDev'));
  var lim = function (k) { return mu.subtract(sd.multiply(k)); };

  var combF = zVV.lt(Z_CUT).and(dVV.lt(-DROP));        // combined rule, flood day
  var combD = cz.lt(Z_CUT).and(cd.lt(-DROP));          // same rule, no-flood day (17 vs 5 Sept)

  var s2wb   = clean(s2water(s2composite('2026-08-15', '2026-09-18', CS_MIN), MNDWI_CUT, NDVI_CUT));
  var hand15 = clean(S.select('hand').lte(15));
  var slope5 = clean(S.select('slope').lte(5));

  var ml   = despeck(clean(chance.gt(CUTOFF)).and(land), MIN_PATCH);   // final ML flood map
  var crop = clean(ee.ImageCollection('ESA/WorldCover/v200').first().select('Map').eq(40));

  // ---- Map layers ----
  Map.addLayer(S.select('VV_before'), {min: -25, max: 0}, 'VV before (5 + 17 Sept)', false);
  Map.addLayer(S.select('VV_flood'),  {min: -25, max: 0}, 'VV flood (29 Sept)', false);
  Map.addLayer(chance, {min: 0, max: 1, palette: ['ffffff', '90caf9', '1565c0', '0d1b5e']}, 'Chance of water', false);
  Map.addLayer(combF.and(land).selfMask(), {palette: ['ff9f1c']}, 'Combined rule flood', false);
  Map.addLayer(combD.and(land).selfMask(), {palette: ['ff00ff']}, 'Combined rule on dry day (false alarms)', false);
  Map.addLayer(ml.selfMask(), {palette: ['d62828']}, 'ML flood map (final)');
  Map.addLayer(ml.and(crop).selfMask(), {palette: ['1565c0']}, 'Flooded cropland', false);

  // ---- All areas in one pass ----
  var D = {district: ee.Image(1), crop: crop};
  [1, 1.5, 2, 2.5].forEach(function (k) {
    var t = String(k * 10);
    D['r1f_' + t] = dVV.lt(lim(k)).and(land); D['r1d_' + t] = cd.lt(lim(k)).and(land);
  });
  D.zf = zVV.lt(Z_CUT).and(land);      D.zd = cz.lt(Z_CUT).and(land);
  D.df = dVV.lt(-DROP).and(land);      D.dd = cd.lt(-DROP).and(land);
  D.m0f = combF;                       D.m0d = combD;
  D.m1f = combF.and(land);             D.m1d = combD.and(land);
  D.m2f = D.m1f.and(s2wb.not());       D.m2d = D.m1d.and(s2wb.not());
  D.m3f = D.m1f.and(hand15);           D.m3d = D.m1d.and(hand15);
  D.m4f = D.m3f.and(slope5);           D.m4d = D.m3d.and(slope5);
  [3, 4, 5, 6, 7].forEach(function (c) {
    D['ml' + c] = despeck(clean(chance.gt(c / 10)).and(land), MIN_PATCH);
  });
  D.ml_raw = clean(chance.gt(CUTOFF)).and(land);
  D.comb_in_ml = D.m1f.and(ml);
  D.ml_crop = ml.and(crop);
  if (USE_ORIGINAL) {
    var old = ee.Image(ASSET_ORIGINAL);
    D.orig = clean(old.select('chance').gt(0.5).and(old.select('VV_before').gte(-16))
                   .and(old.select('water_before').lt(0.5)));
    D.orig_and_ml = D.orig.and(D.ml_raw);
  }
  var A = sumAreas(D, SCALE);

  // ---- People exposed (GHSL 2025, summed on its own 100 m Mollweide grid) ----
  var pop = ee.Image('JRC/GHSL/P2023A/GHS_POP/2025');
  var share = ml.reduceResolution({reducer: ee.Reducer.mean(), maxPixels: 1024})
                .reproject({crs: pop.projection()});
  var P = ee.Image.cat([pop.rename('pop'), pop.multiply(share).rename('exposed')])
    .reduceRegion({reducer: ee.Reducer.sum(), geometry: aoi, crs: pop.projection(), scale: 100,
                   maxPixels: 1e10, tileScale: 8});

  var R = A.combine(P);
  Export.table.toDrive({collection: ee.FeatureCollection([ee.Feature(null, R)]),
                        description: 'gandak_results_20m', folder: DRIVE_FOLDER, fileFormat: 'CSV'});

  print('STEP 4 results (1-3 minutes). If it times out, run the "gandak_results_20m" task instead.');
  ee.Dictionary(R).combine(ee.Dictionary({mu: mu, sd: sd})).evaluate(function (r, err) {
    if (err) { print('Error:', err); return; }
    function pc(x, y) { return y > 0 ? Math.round(1000 * x / y) / 10 : null; }
    function row(label, f, d) { return [label, Math.round(r[f]), Math.round(r[d]), pc(r[d], r[f])]; }

    print('Change: mean ' + r.mu.toFixed(2) + ' dB, SD ' + r.sd.toFixed(2) + ' dB');
    var t1 = [['Rule (dark mask applied)', 'Flood day km2', 'Dry day km2', 'False share %']];
    [1, 1.5, 2, 2.5].forEach(function (k) {
      var t = String(k * 10);
      t1.push(row('Rule 1, k = ' + k + ' (limit ' + (r.mu - k * r.sd).toFixed(1) + ' dB)', 'r1f_' + t, 'r1d_' + t));
    });
    t1.push(row('z only (z < ' + Z_CUT + ')', 'zf', 'zd'));
    t1.push(row('Drop only (> ' + DROP + ' dB)', 'df', 'dd'));
    t1.push(row('Combined rule (both)', 'm1f', 'm1d'));
    print('1. Rules and the dry-day test', ui.Chart(t1).setChartType('Table'));

    var t2 = [['Mask (combined rule)', 'Flood day km2', 'Dry day km2', 'False share %']];
    t2.push(row('No mask', 'm0f', 'm0d'));
    t2.push(row('Dark before < ' + DARK + ' dB (final)', 'm1f', 'm1d'));
    t2.push(row('+ Sentinel-2 water before (15 Aug - 17 Sept)', 'm2f', 'm2d'));
    t2.push(row('+ HAND <= 15 m', 'm3f', 'm3d'));
    t2.push(row('+ HAND <= 15 m + slope <= 5 deg', 'm4f', 'm4d'));
    print('2. Masks', ui.Chart(t2).setChartType('Table'));

    var t3 = [['ML map', 'Flood km2']];
    [3, 4, 5, 6, 7].forEach(function (c) { t3.push(['Cut-off 0.' + c + ', patches < ' + MIN_PATCH + ' px removed', Math.round(r['ml' + c])]); });
    t3.push(['Cut-off ' + CUTOFF + ', specks kept', Math.round(r.ml_raw)]);
    if (USE_ORIGINAL) t3.push(['Original project map', Math.round(r.orig)]);
    print('3. ML map vs cut-off', ui.Chart(t3).setChartType('Table'));
    print('Combined-rule flood inside the ML map: ' + pc(r.comb_in_ml, r.m1f) + '%' +
          (USE_ORIGINAL ? ' | original map also in new map: ' + pc(r.orig_and_ml, r.orig) + '%' : ''));

    print('4. Impact (final ML map): flood ' + Math.round(r['ml' + Math.round(CUTOFF * 10)]) + ' km2 | flooded cropland ' +
          Math.round(r.ml_crop) + ' km2 of ' + Math.round(r.crop) + ' (' + pc(r.ml_crop, r.crop) + '%) | people exposed ' +
          Math.round(r.exposed).toLocaleString() + ' of ' + Math.round(r.pop).toLocaleString() +
          ' (' + pc(r.exposed, r.pop) + '%) | district ' + Math.round(r.district) + ' km2');
  });
}

// =====================================================================
// STEP 5: map values at the judged check points (for Colab Part B)
// =====================================================================
if (STEP === 5) {
  var chance5 = ee.Image(ASSET_CHANCE);
  var land5 = clean(ee.Image(ASSET_STACK).select('land'));
  var maps = ee.Image.cat([3, 4, 5, 6, 7].map(function (c) {     // the final maps: cut-off, dark mask, specks removed
    return despeck(clean(chance5.gt(c / 10)).and(land5), MIN_PATCH).rename('ml' + c);
  })).addBands(chance5);
  var wc = ee.ImageCollection('ESA/WorldCover/v200').first().select('Map');
  var pts = ee.FeatureCollection(ASSET_JUDGE);
  pts = wc.reduceRegions({collection: pts, reducer: ee.Reducer.first().setOutputs(['worldcover']),
                          scale: 10});                                  // WorldCover at its own 10 m
  var vals = maps.reduceRegions({collection: pts, reducer: ee.Reducer.first(),
                                 scale: SCALE, crs: CRS});              // maps at 20 m, as reported
  Export.table.toDrive({collection: vals, description: 'gandak_judge_values_v2', folder: DRIVE_FOLDER,
                        fileFormat: 'CSV'});
  print('STEP 5: start "gandak_judge_values_v2" in the Tasks tab. Points:', vals.size());
}

