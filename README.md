# Soil-Erosion-RUSLE-Model
Soil Erosion and Hazard Mapping in GEE using RUSLE. Integrates DEMs, rainfall, soil, land cover, and NDVI to compute annual soil loss, classify hazard levels, and identify critical erosion hotspots. Outputs include soil loss, hazard, and hotspot maps for research and land management

//  ROI
var dataset = ee.FeatureCollection('WWF/HydroSHEDS/v1/Basins/hybas_4');
var ROI = dataset.filter(ee.Filter.eq('HYBAS_ID', 1040909890));
Map.centerObject(ROI, 7);
Map.addLayer(ROI, {}, 'ROI');

// DEM, Slope, Flow Accumulation
var dem = ee.Image('USGS/SRTMGL1_003').select('elevation').clip(ROI);
var slopeDeg = ee.Terrain.slope(dem).rename('Slope_deg');
var slopeRad = slopeDeg.multiply(Math.PI / 180).rename('Slope_rad');
var sinSlope = slopeRad.sin();
var demSmooth = dem.focal_mean(1).clip(ROI);

var flowAcc = ee.Image('WWF/HydroSHEDS/15ACC').clip(ROI).resample('bilinear').rename('Flow_Accum');
var cellSize = ee.Number(30);  // SRTM 30 m
var upslopeLength = flowAcc.multiply(cellSize).rename('Upslope_Length');

Map.addLayer(slopeDeg, {min: 0.02, max: 0.74, palette: ['blue','yellow','red']}, 'Slope (°)');
Map.addLayer(flowAcc.log(), {min: 0, max: 10, palette: ['white','lightblue','blue','navy']}, 'Log Flow Accum');

// R-FACTOR (Rainfall Erosivity)
var CHIRPS = ee.ImageCollection("UCSB-CHG/CHIRPS/PENTAD")
  .filterDate('2017-01-01', '2018-01-01')
  .select('precipitation')
  .sum()
  .clip(ROI);

var R_factor = CHIRPS.multiply(0.35).add(38.5).rename('R');
Map.addLayer(R_factor, {min: 310, max: 587, palette: ['orange','green','darkblue','skyblue','red']}, 'R-Factor', false);

//  K-FACTOR (Soil Erodibility)
var soil = ee.Image("OpenLandMap/SOL/SOL_TEXTURE-CLASS_USDA-TT_M/v02").select('b0').clip(ROI);
var K = soil.expression(
  "(b('b0') > 11) ? 0.053 :" +
  "(b('b0') > 10) ? 0.0170 :" +
  "(b('b0') > 9) ? 0.045 :" +
  "(b('b0') > 8) ? 0.050 :" +
  "(b('b0') > 7) ? 0.0499 :" +
  "(b('b0') > 5) ? 0.0264 :" +
  "(b('b0') > 4) ? 0.0234 :" +
  "(b('b0') > 3) ? 0.0394 :" +
  "(b('b0') > 2) ? 0.0364 :" +
  "(b('b0') > 1) ? 0.0341 :" +
  "(b('b0') > 0) ? 0.0288 : 0"
).rename('K').clip(ROI);
Map.addLayer(K, {min: 0.01, max: 0.053, palette: ['darkgreen','red','gold','skyblue','blue']}, 'K-Factor', false);

//  LS FACTOR (MERIT DEM)
var merit = ee.Image("MERIT/Hydro/v1_0_1").clip(ROI);
var dem_merit = merit.select("elv").rename("Elevation");
var upg = merit.select("upg").rename("Upstream_Pixels");
var hillshade = ee.Terrain.hillshade(dem_merit, 315, 45);
Map.addLayer(hillshade, {min: 100, max: 255, palette: ['000000','444444','888888','bbbbbb','ffffff']}, 'Hillshade');

var slopeDeg_merit = ee.Terrain.slope(dem_merit);
var slopeRad_merit = slopeDeg_merit.multiply(Math.PI / 180);
var sinSlope_merit = slopeRad_merit.sin();

var beta = sinSlope_merit.divide(0.0896).divide(sinSlope_merit.pow(0.8).multiply(3).add(0.56));
var m = beta.divide(beta.add(1)).rename("m").clamp(0, 1);

var flowLength_m = upg.multiply(cellSize);
var L_term = flowLength_m.divide(22.13).pow(m);
var S_term = sinSlope_merit.pow(2).multiply(65.41).add(sinSlope_merit.multiply(4.56)).add(0.065);
var LS = L_term.multiply(S_term).where(L_term.multiply(S_term).lt(0),0)
                                  .where(L_term.multiply(S_term).gt(100),100)
                                  .rename("LS");
Map.addLayer(LS, {min:0,max:10,palette:['darkgreen','yellow','orange','red']}, "LS Factor");

//  NDVI & C-FACTOR (Sentinel-2)
var S2 = ee.ImageCollection('COPERNICUS/S2_HARMONIZED')
  .filterBounds(ROI)
  .filterDate('2018-01-01','2018-12-31')
  .filter(ee.Filter.lt('CLOUDY_PIXEL_PERCENTAGE', 1))
  .map(function(img) {
    return img.multiply(0.0001).copyProperties(img, img.propertyNames());
  })
  .median()
  .clip(ROI);
var NDVI = S2.normalizedDifference(['B8','B4']).rename('NDVI');
var alpha = ee.Number(-2);
var C_raw = NDVI.multiply(alpha).divide(ee.Image(1).subtract(NDVI)).exp();
var minMax = C_raw.reduceRegion({reducer: ee.Reducer.minMax(), geometry: ROI, scale: 30, maxPixels: 1e13});
var C = C_raw.subtract(ee.Number(minMax.get('NDVI_min'))).divide(ee.Number(minMax.get('NDVI_max')).subtract(ee.Number(minMax.get('NDVI_min')))).rename('C');
Map.addLayer(C, {min:0,max:1,palette:['blue','green','yellow','orange','red']}, 'C-Factor');

//  P-FACTOR (Land Cover & Slope)
var lulc = ee.ImageCollection('MODIS/061/MCD12C1').select('Majority_Land_Cover_Type_1')
  .filterDate('2017-01-01','2018-01-01').first().clip(ROI);

var P_lulc = lulc.expression(
  "(b('Majority_Land_Cover_Type_1') == 0) ? 1.0 :" + 
  "(b('Majority_Land_Cover_Type_1') == 16) ? 1.0 :" + 
  "(b('Majority_Land_Cover_Type_1') >= 1 && b('Majority_Land_Cover_Type_1') <= 5) ? 0.4 :" +
  "(b('Majority_Land_Cover_Type_1') == 6 || b('Majority_Land_Cover_Type_1') == 7) ? 0.6 :" +
  "(b('Majority_Land_Cover_Type_1') == 10) ? 0.5 :" +
  "(b('Majority_Land_Cover_Type_1') == 12) ? 0.3 :" +
  "(b('Majority_Land_Cover_Type_1') == 13) ? 0.9 :" +
  "0.8"
).rename('P_LULC');

var P_slope = slopeDeg.expression(
  's <= 5 ? 0.55 :' +
  's <= 10 ? 0.6 :' +
  's <= 20 ? 0.8 :' +
  '1.0', {'s': slopeDeg}
).rename('P_Slope');

var P_final = P_lulc.multiply(P_slope).rename('P').clip(ROI);
Map.addLayer(P_final, {min:0,max:1,palette:['blue','green','yellow','orange','red']}, 'P-Factor');

//  Soil Loss Computation (R*K*LS*C*P)
var A = R_factor.multiply(K).multiply(LS).multiply(C).multiply(P_final).rename('Soil_Loss').clip(ROI);
var A_capped = A.where(A.lt(0),0).where(A.gt(200),200).rename('Soil_Loss_Capped');

Map.addLayer(A_capped, {
  min:0.076,max:3.739,
  palette:['blue','cyan','green','yellow','orange','red','brown']
}, 'Capped Soil Loss');

//  Hazard Classification
var hazard = A_capped.expression(
  "b('Soil_Loss_Capped') <= 0.5 ? 1 :" +
  "b('Soil_Loss_Capped') <= 2 ? 2 :" +
  "b('Soil_Loss_Capped') <= 5 ? 3 :" +
  "b('Soil_Loss_Capped') <= 10 ? 4 :" +
  "b('Soil_Loss_Capped') <= 50 ? 5 :" +
  "6"
).rename('Erosion_Hazard').clip(ROI);

Map.addLayer(hazard, {min:1,max:6,palette:['#00FFFF','#00FF00','#FFFF00','#FFA500','#FF0000','#800000']}, 'Erosion Hazard');

// Critical Hotspots
var criticalHotspots = hazard.updateMask(hazard.gte(5)).rename('Critical_Hotspots');
Map.addLayer(criticalHotspots, {min:5,max:6,palette:['FF0000','8B0000']}, 'Critical Erosion Hotspots');
