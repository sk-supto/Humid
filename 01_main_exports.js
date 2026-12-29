/******************************************************************************
 * 01_main_exports.js
 * Bangladesh pre-monsoon humid heat and urban greenness: all inputs that
 * do not need cell-level extraction. Its companion, 02_city_cells.js,
 * exports the 1 km city and ring cells built from the BBS 2022 census
 * city-corporation boundaries; the two scripts are independent and can run
 * at the same time.
 *
 * What this script exports (27 tasks, Drive folder BD_HumidHeat_GEE):
 *   T01-T03  ERA5-Land heat index and meteorology, native 0.1 deg grid,
 *            monthly values per year for three time definitions
 *            (12:00-16:00 BST mean, used by the downscaling workflow; 12:00/15:00 mean;
 *            12:00/15:00 maximum) and the seasonal maximum of daily values
 *   T04-T05  ERA5-Land hourly (12:00-16:00 BST) and daily aggregates at
 *            43 weather stations and 12 city-corporation reference points (tables)
 *   T06      daily Terra and Aqua LST, QC and view time at the stations (table)
 *   T07-T08  greenness, leaf area, fPAR, Landsat EVI/NDVI, Dynamic World,
 *            built-up, water, elevation and LCZ in 0.5, 1 and 2 km station
 *            buffers (tables)
 *   T09-T25  500 m layers on one UTM 46N grid (Bangladesh + ~25 km fringe)
 *   T26-T27  1 km inputs of the downscaling workflow, 2003-2020,
 *            and ERA5-Land monthly net solar radiation and dew point
 *
 * HOW TO RUN
 *   1. Paste the whole script into https://code.earthengine.google.com, click Run.
 *   2. Console prints and map layers are previews only; a preview error does
 *      NOT stop the exports.
 *   3. Tasks tab: click RUN on every task T01 ... T27 (accept the defaults).
 *   4. When all tasks finish, download the Drive folder BD_HumidHeat_GEE.
 *
 * Integer exports: stored as round(value * SCALE) in Int16, -32768 = no data;
 * the SCALE is part of each file name (x100, x1000, x10000).
 ******************************************************************************/

// ============================ 1. PARAMETERS ==================================
var START_YEAR = 2003;  // first full MAM season of MODIS Aqua; start of the study period
var END_YEAR   = 2024;  // last complete MAM season with all inputs at the time of writing
var SRC_END    = 2020;  // end year of the downscaling workflow
var MONTH_START = 3, MONTH_END = 5;  // March-May, pre-monsoon season

// ERA5-Land time is UTC; Bangladesh Standard Time (BST) = UTC+6.
var SYNOP_HOURS = [6, 9];             // 12:00 and 15:00 BST, the synoptic hours of BMD/ISD town stations
var WIN_START = 6, WIN_END = 10;      // 12:00-16:00 BST, midday exposure window

// QA rules (product user guides)
var LST_MAX_ERR_CODE = 0;  // MOD11/MYD11 QC bits 6-7 = 0 -> LST error <= 1 K (Wan, 2014, MOD11 user's guide)
var VI_MAX_SUMMARYQA = 1;  // MOD13 SummaryQA 0 good, 1 marginal (Didan et al., 2015, MOD13 user guide)
var LAI_URBAN_FILL   = 250;// MOD15/MCD15 fill code 'urban/built-up' (Myneni et al., MOD15 user's guide)
var LS_QA_MASK = 59;       // Landsat C2 QA_PIXEL bits 0,1,3,4,5 = fill, dilated cloud, cloud, shadow, snow (USGS C2 L2 guide)
var BUFFERS_M = [500, 1000, 2000];   // station buffer radii; 1 km is the pre-declared primary exposure support

var FOLDER = 'BD_HumidHeat_GEE';

// 500 m grid, EPSG:32646 (UTM 46N); origin and extent are multiples of 5 km so 1 km
// (2x2) and 2.5 km (5x5) aggregation is exact. Window = Bangladesh + ~25 km fringe.
var CRS = 'EPSG:32646';
var X0 = -50000, X1 = 500000, Y0 = 2250000, Y1 = 2990000;
var RES = 500;
var T500 = [RES, 0, X0, 0, -RES, Y1];
var T1000 = [1000, 0, X0, 0, -1000, Y1];
var region = ee.Geometry.Rectangle({coords: [X0, Y0, X1, Y1], proj: CRS, geodesic: false});
var regionLL = ee.Geometry.Rectangle({coords: [87.75, 20.35, 92.95, 26.90], proj: 'EPSG:4326', geodesic: false});
var NODATA = -32768;
var YEARS = ee.List.sequence(START_YEAR, END_YEAR);
var SRC_YEARS = ee.List.sequence(START_YEAR, SRC_END);

// Bangladesh stations in NOAA ISD active after 2003 (isd-history.csv country codes BG and BD;
// USAF-WBAN, name, lat, lon). Station observations themselves are processed outside GEE.
var STATIONS = [
  ['418500-99999', 'TETULIA PANCHAGOR', 26.350, 88.600],
  ['418520-99999', 'THAKURGAON', 26.017, 88.400],
  ['418560-99999', 'RAJSHAHI', 24.383, 88.600],
  ['418580-99999', 'SAIDPUR', 25.750, 88.917],
  ['418590-99999', 'RANGPUR', 25.733, 89.233],
  ['418621-99999', 'RAJARHAT KURIGRAM', 25.800, 89.550],
  ['418630-99999', 'DINAJPUR', 25.650, 88.683],
  ['418830-99999', 'BOGRA', 24.850, 89.367],
  ['418860-99999', 'MYMENSINGH', 24.717, 90.433],
  ['418900-99999', 'SYLHET A.P.', 24.967, 91.883],
  ['418910-99999', 'OSMANI INTL SYLHET', 24.963, 91.867],
  ['418950-99999', 'SHAH MOKHDUM', 24.437, 88.617],
  ['418980-99999', 'SERAJGONJ', 24.450, 89.700],
  ['419070-99999', 'ISHURDI', 24.153, 89.049],
  ['419090-99999', 'TANGAIL', 24.250, 89.933],
  ['419150-99999', 'SRIMANGAL', 24.300, 91.733],
  ['419210-99999', 'JOYDEVPUR', 23.983, 90.417],
  ['419220-99999', 'HAZRAT SHAHJALAL INTL', 23.843, 90.398],
  ['419230-99999', 'TEJGAON', 23.779, 90.383],
  ['419260-99999', 'CHUADANGA', 23.650, 88.817],
  ['419290-99999', 'FARIDPUR', 23.600, 89.850],
  ['419330-99999', 'COMILLA', 23.433, 91.183],
  ['419360-99999', 'JASHORE', 23.184, 89.161],
  ['419390-99999', 'MADARIPUR', 23.167, 90.183],
  ['419410-99999', 'CHANDPUR', 23.267, 90.700],
  ['419430-99999', 'FENI', 23.033, 91.417],
  ['419460-99999', 'SATKHIRA', 22.717, 89.083],
  ['419470-99999', 'KHULNA', 22.783, 89.533],
  ['419500-99999', 'BARISAL', 22.750, 90.367],
  ['419510-99999', 'BHOLA', 22.683, 90.650],
  ['419530-99999', 'MAIJDICOURT', 22.867, 91.100],
  ['419580-99999', 'MONGLA', 22.600, 89.500],
  ['419600-99999', 'PATUAKHALI', 22.333, 90.333],
  ['419630-99999', 'HATIA', 22.433, 91.100],
  ['419640-99999', 'SANDWIP', 22.483, 91.433],
  ['419650-99999', 'SITAKUNDU', 22.583, 91.700],
  ['419660-99999', 'RANGAMATI', 22.533, 92.200],
  ['419770-99999', 'CHITTAGONG AMBAGAN', 22.350, 91.817],
  ['419780-99999', 'SHAH AMANAT INTL', 22.250, 91.813],
  ['419840-99999', 'KHEPUPARA', 21.983, 90.233],
  ['419890-99999', 'KUTUBDIA', 21.817, 91.850],
  ['419920-99999', 'COXS BAZAR', 21.452, 91.964],
  ['419980-99999', 'TEKNAF', 20.867, 92.300]
];

// City-corporation reference points: a point on the surface of each BBS 2022 census city-corporation
// polygon. Background reference only: ERA5-Land has no urban land-surface scheme,
// so its value at the city cell is a regional reference, not an urban value.
var CITIES = [
  ['Chattogram', 22.3431, 91.8099],
  ['Cumilla', 23.4359, 91.1888],
  ['Dhaka North', 23.8201, 90.4118],
  ['Dhaka South', 23.7266, 90.4298],
  ['Gazipur', 23.9894, 90.3548],
  ['Narayanganj', 23.6412, 90.5163],
  ['Khulna', 22.8379, 89.5356],
  ['Rajshahi', 24.3833, 88.6221],
  ['Barishal', 22.6999, 90.349],
  ['Mymensingh', 24.7433, 90.4085],
  ['Rangpur', 25.7507, 89.2289],
  ['Sylhet', 24.8931, 91.8718]
];

var stations = ee.FeatureCollection(STATIONS.map(function (s) {
  return ee.Feature(ee.Geometry.Point([s[3], s[2]]), {site: s[0], name: s[1], type: 'station'});
}));
var cityPts = ee.FeatureCollection(CITIES.map(function (c) {
  return ee.Feature(ee.Geometry.Point([c[2], c[1]]), {site: c[0], name: c[0], type: 'city'});
}));
var sites = stations.merge(cityPts);
var bufferList = [];
STATIONS.forEach(function (s) {
  BUFFERS_M.forEach(function (r) {
    bufferList.push(ee.Feature(ee.Geometry.Point([s[3], s[2]]).buffer(r, 1),
      {site: s[0], name: s[1], radius_m: r}));
  });
});
var buffers = ee.FeatureCollection(bufferList);

Map.centerObject(region, 7);
Map.addLayer(ee.Image().paint(region, 1, 2), {palette: ['red']}, 'analysis window');
Map.addLayer(buffers.filter(ee.Filter.eq('radius_m', 2000)), {color: 'blue'}, 'station 2 km buffers');

// ============================ 2. HELPERS =====================================
function annualStack(fn, prefix, years) {
  years = years || YEARS;
  var names = years.map(function (y) { return ee.String(prefix).cat(ee.Number(y).format('%d')); });
  return ee.ImageCollection.fromImages(years.map(fn)).toBands().rename(names);
}
function mam(col, y) {
  y = ee.Number(y);
  return col.filter(ee.Filter.calendarRange(y, y, 'year'))
            .filter(ee.Filter.calendarRange(MONTH_START, MONTH_END, 'month'));
}
function pack(img, scale) { return img.multiply(scale).round().unmask(NODATA).toInt16(); }
function exp500(img, name) {
  Export.image.toDrive({image: img, description: name, folder: FOLDER, fileNamePrefix: name,
    region: region, crs: CRS, crsTransform: T500, maxPixels: 1e10, fileFormat: 'GeoTIFF',
    formatOptions: {cloudOptimized: true}});
}
function expTable(fc, name, cols) {
  Export.table.toDrive({collection: fc, description: name, folder: FOLDER, fileFormat: 'CSV', selectors: cols});
}

// ============================ 3. ERA5-LAND ===================================
var ERA = ee.ImageCollection('ECMWF/ERA5_LAND/HOURLY')
  .filterDate(ee.Date.fromYMD(START_YEAR, 1, 1), ee.Date.fromYMD(END_YEAR + 1, 1, 1))
  .filter(ee.Filter.calendarRange(MONTH_START, MONTH_END, 'month'))
  .select(['temperature_2m', 'dewpoint_temperature_2m', 'u_component_of_wind_10m', 'v_component_of_wind_10m']);
var eraProjInfo = ee.Image(ERA.first()).select('temperature_2m').projection().getInfo();
function expEra(img, name) {
  Export.image.toDrive({image: img.toFloat(), description: name, folder: FOLDER, fileNamePrefix: name,
    region: regionLL, crs: eraProjInfo.crs, crsTransform: eraProjInfo.transform,
    maxPixels: 1e10, fileFormat: 'GeoTIFF'});
}

// NOAA/NWS heat index (Rothfusz regression with the NWS adjustments; simple formula when the
// mean of the simple HI and T is below 80 F). RH from T and Td by the Magnus form
// (Alduchov and Eskridge, 1996: 17.625, 243.04 C). Same formula is used for the stations in Python.
function heatIndexC(T, Td) {
  var RH = Td.multiply(17.625).divide(Td.add(243.04)).exp()
    .divide(T.multiply(17.625).divide(T.add(243.04)).exp()).multiply(100).min(100);
  var TF = T.multiply(1.8).add(32);
  var simple = TF.add(61.0).add(TF.subtract(68.0).multiply(1.2)).add(RH.multiply(0.094)).multiply(0.5);
  var full = TF.expression(
    '-42.379 + 2.04901523*T + 10.14333127*R - 0.22475541*T*R - 0.00683783*T*T' +
    ' - 0.05481717*R*R + 0.00122874*T*T*R + 0.00085282*T*R*R - 0.00000199*T*T*R*R', {T: TF, R: RH});
  var adjLow = ee.Image(13).subtract(RH).divide(4)
    .multiply(ee.Image(17).subtract(TF.subtract(95).abs()).max(0).divide(17).sqrt());
  var adjHigh = RH.subtract(85).divide(10).multiply(ee.Image(87).subtract(TF).divide(5));
  full = full.subtract(adjLow.multiply(RH.lt(13).and(TF.gte(80)).and(TF.lte(112))))
             .add(adjHigh.multiply(RH.gt(85).and(TF.gte(80)).and(TF.lte(87))));
  var hiF = simple.where(simple.add(TF).divide(2).gte(80), full);
  return {hi: hiF.subtract(32).divide(1.8), rh: RH};
}
function eraHourly(img) {
  var T = img.select('temperature_2m').subtract(273.15);
  var Td = img.select('dewpoint_temperature_2m').subtract(273.15);
  var ws = img.select('u_component_of_wind_10m').hypot(img.select('v_component_of_wind_10m'));
  var h = heatIndexC(T, Td);
  return ee.Image.cat([h.hi.rename('hi'), T.rename('ta'), Td.rename('td'), h.rh.rename('rh'), ws.rename('ws')])
    .copyProperties(img, ['system:time_start']);
}
var windowFilter = ee.Filter.calendarRange(WIN_START, WIN_END, 'hour');
var synopFilter = ee.Filter.or(ee.Filter.calendarRange(SYNOP_HOURS[0], SYNOP_HOURS[0], 'hour'),
                               ee.Filter.calendarRange(SYNOP_HOURS[1], SYNOP_HOURS[1], 'hour'));
var DAY_BANDS = ['hiw', 'his', 'hix', 'ta', 'td', 'rh', 'ws'];
var emptyDay = ee.Image.constant([0, 0, 0, 0, 0, 0, 0]).rename(DAY_BANDS).updateMask(0);

// Daily values for one MAM season (only days with all five window hours are kept):
// hiw = mean of hourly HI 12:00-16:00 BST (daily step)
// his = mean of HI at 12:00 and 15:00 BST; hix = maximum of the two; ta/td/rh/ws = 12:00/15:00 means
function eraDaily(y) {
  var s = ee.Date.fromYMD(y, MONTH_START, 1), e = ee.Date.fromYMD(y, MONTH_END + 1, 1);
  var hrs = ERA.filterDate(s, e).filter(windowFilter).map(eraHourly);
  return ee.ImageCollection.fromImages(ee.List.sequence(0, e.difference(s, 'day').subtract(1)).map(function (d) {
    var d0 = s.advance(d, 'day');
    var c = hrs.filterDate(d0, d0.advance(1, 'day'));
    var cs = c.filter(synopFilter);
    var out = ee.Image.cat([c.select('hi').mean().rename('hiw'), cs.select('hi').mean().rename('his'),
      cs.select('hi').max().rename('hix'), cs.select(['ta', 'td', 'rh', 'ws']).mean()]);
    return ee.Image(ee.Algorithms.If(c.size().eq(5), out, emptyDay))
      .set({n: c.size(), month: d0.get('month'), 'system:time_start': d0.millis()});
  })).filter(ee.Filter.eq('n', 5));
}

// Monthly stacks (built client-side so every band has a readable name, e.g. hiw_2007_04)
var hiMonthly = [], metMonthly = [], hiSeasMax = [];
for (var y = START_YEAR; y <= END_YEAR; y++) {
  var daily = eraDaily(y);
  [3, 4, 5].forEach(function (m) {
    var mm = daily.filter(ee.Filter.eq('month', m)).mean();
    var tag = '_' + y + '_' + (m < 10 ? '0' + m : m);
    hiMonthly.push(mm.select(['hiw', 'his', 'hix'], ['hiw' + tag, 'his' + tag, 'hix' + tag]));
    metMonthly.push(mm.select(['ta', 'td', 'rh', 'ws'], ['ta' + tag, 'td' + tag, 'rh' + tag, 'ws' + tag]));
  });
  hiSeasMax.push(daily.select('hiw').max().rename('hiwmax_' + y));
}

// Hourly ERA5-Land at stations and city points, 12:00-16:00 BST, every MAM day (raw K and m/s)
var eraSites = ERA.filter(windowFilter).map(function (img) {
  return img.reduceRegions({collection: sites, reducer: ee.Reducer.first(), scale: 11132})
    .map(function (f) { return f.set('time_utc', img.date().format('YYYY-MM-dd HH')).setGeometry(null); });
}).flatten();

// ERA5-Land daily aggregates at the same points (day boundary as defined by the product, UTC):
// rain, downward solar radiation and daily maximum temperature, 22 Feb - 31 May so the
// rain of the days before 1 March is available as an antecedent-rain covariate
var DAGG = ee.ImageCollection('ECMWF/ERA5_LAND/DAILY_AGGR')
  .filterDate(ee.Date.fromYMD(START_YEAR, 1, 1), ee.Date.fromYMD(END_YEAR + 1, 1, 1))
  .filter(ee.Filter.or(ee.Filter.calendarRange(MONTH_START, MONTH_END, 'month'),
                       ee.Filter.and(ee.Filter.calendarRange(2, 2, 'month'),
                                     ee.Filter.calendarRange(22, 31, 'day_of_month'))))
  .select(['total_precipitation_sum', 'surface_solar_radiation_downwards_sum', 'temperature_2m_max',
           'u_component_of_wind_10m', 'v_component_of_wind_10m']);
var dailySites = DAGG.map(function (img) {
  return img.reduceRegions({collection: sites, reducer: ee.Reducer.first(), scale: 11132})
    .map(function (f) { return f.set('date', img.date().format('YYYY-MM-dd')).setGeometry(null); });
}).flatten();

// ============================ 4. MODIS LST ===================================
function lstClean(img) {
  var qc = img.select('QC_Day');
  var mand = qc.bitwiseAnd(3), err = qc.rightShift(6).bitwiseAnd(3);
  var ok = mand.eq(0).or(mand.eq(1).and(err.lte(LST_MAX_ERR_CODE)));
  return img.select('LST_Day_1km').multiply(0.02).subtract(273.15).updateMask(ok).rename('lst')
    .copyProperties(img, ['system:time_start']);
}
// T06: raw daily LST with QC and view time at the station pixels (QC decoded in Python, so the
// eligible-overpass denominator and the valid-retrieval numerator are both available)
function lstAtStations(colId, sensor) {
  return ee.ImageCollection(colId)
    .filterDate(ee.Date.fromYMD(START_YEAR, 1, 1), ee.Date.fromYMD(END_YEAR + 1, 1, 1))
    .filter(ee.Filter.calendarRange(MONTH_START, MONTH_END, 'month'))
    .map(function (img) {
      var b = img.select('LST_Day_1km').multiply(0.02).subtract(273.15).rename('lst')
        .addBands(img.select('QC_Day').rename('qc'))
        .addBands(img.select('Day_view_time').multiply(0.1).rename('view_time_h'));   // local solar time, h
      return b.reduceRegions({collection: stations, reducer: ee.Reducer.first(), scale: 1000})
        .map(function (f) { return f.set({date: img.date().format('YYYY-MM-dd'), sensor: sensor}).setGeometry(null); });
    }).flatten();
}
var lstStn = lstAtStations('MODIS/061/MOD11A1', 'Terra').merge(lstAtStations('MODIS/061/MYD11A1', 'Aqua'));

var MYD11 = ee.ImageCollection('MODIS/061/MYD11A1').filterBounds(region);
var p1km = ee.Image(MYD11.first()).select('LST_Day_1km').projection();
var lstCol = MYD11.map(lstClean);
var lstStack = annualStack(function (y) { return mam(lstCol, y).mean().setDefaultProjection(p1km).resample('bilinear'); }, 'lst_');
var lstN = annualStack(function (y) { return mam(lstCol, y).count().unmask(0); }, 'nlst_');

// ============================ 5. VEGETATION ==================================
var VI = ee.ImageCollection('MODIS/061/MOD13Q1').merge(ee.ImageCollection('MODIS/061/MYD13Q1'));
var p250 = ee.Image(ee.ImageCollection('MODIS/061/MOD13Q1').first()).select('EVI').projection();
var viCol = VI.map(function (img) {
  return img.select(['EVI', 'NDVI']).multiply(0.0001).updateMask(img.select('SummaryQA').lte(VI_MAX_SUMMARYQA))
    .copyProperties(img, ['system:time_start']);
});
function viAnnual(band) {
  return function (y) {
    return mam(viCol, y).select(band).mean().setDefaultProjection(p250)
      .reduceResolution({reducer: ee.Reducer.mean(), maxPixels: 64});
  };
}
var LAIC = ee.ImageCollection('MODIS/061/MCD15A3H');
var p500 = ee.Image(LAIC.first()).select('Lai').projection();
var laiCol = LAIC.map(function (img) {
  var qc = img.select('FparLai_QC');
  var ok = qc.bitwiseAnd(1).eq(0).and(qc.rightShift(2).bitwiseAnd(1).eq(0))
    .and(qc.rightShift(3).bitwiseAnd(3).eq(0)).and(img.select('Lai').lte(100));
  return img.select('Lai').multiply(0.1).rename('lai').addBands(img.select('Fpar').multiply(0.01).rename('fpar'))
    .updateMask(ok)
    .addBands(img.select('Lai').eq(LAI_URBAN_FILL).rename('ufill'))     // unmasked
    .addBands(ok.rename('lvalid'))                                    // unmasked, 1 = usable retrieval
    .copyProperties(img, ['system:time_start']);
});
function laiAnnual(band) {
  return function (y) { return mam(laiCol, y).select(band).mean().setDefaultProjection(p500).resample('bilinear'); };
}
var ALB = ee.ImageCollection('MODIS/061/MCD43A3').map(function (img) {
  return img.select('Albedo_WSA_shortwave').multiply(0.001)
    .updateMask(img.select('BRDF_Albedo_Band_Mandatory_Quality_shortwave').eq(0))
    .rename('wsa').copyProperties(img, ['system:time_start']);
});

// Landsat 5/7/8/9 Collection 2 Level 2 surface reflectance -> EVI, NDVI (30 m), clear pixels only
function lsPrep(bands) {
  return function (img) {
    var sr = img.select(bands, ['blue', 'red', 'nir']).multiply(0.0000275).add(-0.2);   // C2 L2 scale/offset
    var ok = img.select('QA_PIXEL').bitwiseAnd(LS_QA_MASK).eq(0)
      .and(sr.select('red').gt(0)).and(sr.select('nir').gt(0)).and(sr.select('nir').lte(1));
    var evi = sr.expression('2.5*(n-r)/(n+6*r-7.5*b+1)', {n: sr.select('nir'), r: sr.select('red'), b: sr.select('blue')});
    var ndvi = sr.normalizedDifference(['nir', 'red']);
    return evi.rename('ls_evi').addBands(ndvi.rename('ls_ndvi')).updateMask(ok)
      .copyProperties(img, ['system:time_start']);
  };
}
var LS = ee.ImageCollection('LANDSAT/LT05/C02/T1_L2').map(lsPrep(['SR_B1', 'SR_B3', 'SR_B4']))
  .merge(ee.ImageCollection('LANDSAT/LE07/C02/T1_L2').map(lsPrep(['SR_B1', 'SR_B3', 'SR_B4'])))
  .merge(ee.ImageCollection('LANDSAT/LC08/C02/T1_L2').map(lsPrep(['SR_B2', 'SR_B4', 'SR_B5'])))
  .merge(ee.ImageCollection('LANDSAT/LC09/C02/T1_L2').map(lsPrep(['SR_B2', 'SR_B4', 'SR_B5'])));

// Dynamic World (10 m, from June 2015): MAM mean class probabilities
var DW_BANDS = ['trees', 'crops', 'built', 'water', 'grass', 'flooded_vegetation'];
var DW = ee.ImageCollection('GOOGLE/DYNAMICWORLD/V1').select(DW_BANDS);
var emptyDW = ee.Image.constant([0, 0, 0, 0, 0, 0]).rename(DW_BANDS).updateMask(0);
function dwAnnual(y) {
  y = ee.Number(y);
  return ee.Image(ee.Algorithms.If(y.gte(2016), mam(DW, y).mean(), emptyDW)).rename(DW_BANDS);
}

// ============================ 6. STATION BUFFER EXPOSURES (T07, T08) =========
var buffersBound = buffers.geometry().bounds();
var lsLocal = LS.filterBounds(buffersBound);
var dwLocal = DW.filterBounds(buffersBound);
var bufferAnnual = YEARS.map(function (y) {
  y = ee.Number(y);
  var evi = mam(viCol, y).select(['EVI', 'NDVI'], ['modis_evi', 'modis_ndvi']).mean();
  var lai = mam(laiCol, y).select(['lai', 'fpar']).mean();
  var lmeta = mam(laiCol, y).select(['ufill', 'lvalid']).mean();
  var ls = mam(lsLocal, y);
  var lsImg = ls.select(['ls_evi', 'ls_ndvi']).median()
    .addBands(ls.select('ls_evi').count().rename('ls_nobs'));
  var dw = ee.Image(ee.Algorithms.If(y.gte(2016), mam(dwLocal, y).mean(), emptyDW)).rename(DW_BANDS);
  var img = ee.Image.cat([evi, lai, lmeta, lsImg, dw]);
  return img.reduceRegions({collection: buffers, reducer: ee.Reducer.mean(), scale: 30, crs: CRS, tileScale: 4})
    .map(function (f) { return f.set('year', y).setGeometry(null); });
});
var bufferAnnualFC = ee.FeatureCollection(bufferAnnual).flatten();

var GHSL_EPOCHS = [2000, 2005, 2010, 2015, 2020, 2025];
var builtFrac = ee.Image.cat(GHSL_EPOCHS.map(function (e) {
  return ee.Image('JRC/GHSL/P2023A/GHS_BUILT_S/' + e).select('built_surface').divide(10000).rename('built_' + e);
}));
var height = ee.Image('JRC/GHSL/P2023A/GHS_BUILT_H/2018').select('built_height').rename('bheight_2018');
var gsw = ee.Image('JRC/GSW1_4/GlobalSurfaceWater').select('occurrence').unmask(0);
var FAB = ee.ImageCollection('projects/sat-io/open-datasets/FABDEM');
var dem = FAB.mosaic().select([0]).rename('dem').setDefaultProjection(ee.Image(FAB.first()).projection());
var LCZC = ee.ImageCollection('RUB/RUBCLIM/LCZ/global_lcz_map/latest');
var lcz = LCZC.mosaic().select('LCZ_Filter').setDefaultProjection(ee.Image(LCZC.first()).projection());
var LCZ_K = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17];
var lczBands = ee.Image.cat(LCZ_K.map(function (k) { return lcz.eq(k).rename('lcz_' + k); }));
var bufferStaticFC = ee.Image.cat([builtFrac, height, gsw.rename('water_occ'), gsw.gte(50).rename('water_frac50'),
    dem, lczBands])
  .reduceRegions({collection: buffers, reducer: ee.Reducer.mean(), scale: 30, crs: CRS, tileScale: 4})
  .map(function (f) { return f.setGeometry(null); });

// ============================ 7. 500 m GRIDS ==================================
var LC = ee.ImageCollection('MODIS/061/MCD12Q1').filterDate(ee.Date.fromYMD(START_YEAR, 1, 1), ee.Date.fromYMD(END_YEAR + 1, 1, 1));
var lcNames = LC.aggregate_array('system:time_start').map(function (t) { return ee.String('lc_').cat(ee.Date(t).format('YYYY')); });
var lcStack = LC.select('LC_Type1').toBands().rename(lcNames);   // IGBP class 13 = urban and built-up

var VIIRS = ee.ImageCollection('NOAA/VIIRS/DNB/ANNUAL_V22');
var ntlvStack = annualStack(function (y) {
  y = ee.Number(y);
  return ee.Image(VIIRS.filter(ee.Filter.calendarRange(y, y, 'year')).first()).select('average_masked').unmask(0);
}, 'ntlv_', ee.List.sequence(2013, END_YEAR));        // nW cm-2 sr-1; 2013 = first full VIIRS year
var HNTL_DMSP = ee.ImageCollection('projects/sat-io/open-datasets/Harmonized_NTL/dmsp');
var HNTL_VIIRS = ee.ImageCollection('projects/sat-io/open-datasets/Harmonized_NTL/viirs');
var ntlhStack = annualStack(function (y) {
  y = ee.Number(y);
  var src = ee.ImageCollection(ee.Algorithms.If(y.lte(2013), HNTL_DMSP, HNTL_VIIRS));   // Li et al. (2020)
  return src.filter(ee.Filter.calendarRange(y, y, 'year')).mosaic().select([0]).toFloat();
}, 'ntlh_', ee.List.sequence(START_YEAR, 2021));

var WP = ee.ImageCollection('WorldPop/GP/100m/pop').filterBounds(region);
var pWP = ee.Image(WP.first()).projection();
var wpStack = annualStack(function (y) {
  return WP.filter(ee.Filter.eq('year', ee.Number(y))).mosaic().select('population').setDefaultProjection(pWP)
    .divide(ee.Image.pixelArea()).reduceResolution({reducer: ee.Reducer.mean(), maxPixels: 64}).multiply(RES * RES);
}, 'pop_', ee.List.sequence(START_YEAR, 2020));            // people per 500 m cell

var ghslGrid = ee.Image.cat(GHSL_EPOCHS.map(function (e) {
    return ee.Image('JRC/GHSL/P2023A/GHS_BUILT_S/' + e).select('built_surface').divide(10000)
      .reduceResolution({reducer: ee.Reducer.mean(), maxPixels: 64}).rename('built_' + e);
  }).concat(GHSL_EPOCHS.map(function (e) {
    return ee.Image('JRC/GHSL/P2023A/GHS_POP/' + e).select('population_count').divide(10000)
      .reduceResolution({reducer: ee.Reducer.mean(), maxPixels: 64}).multiply(RES * RES).rename('ghspop_' + e);
  })))
  .addBands(height.reduceResolution({reducer: ee.Reducer.mean(), maxPixels: 64}));
var lczGrid = lczBands.reduceResolution({reducer: ee.Reducer.mean(), maxPixels: 64});
var terrainWater = ee.Image.cat([
  dem.reduceResolution({reducer: ee.Reducer.mean(), maxPixels: 1024}).rename('dem_mean'),
  dem.reduceResolution({reducer: ee.Reducer.stdDev(), maxPixels: 1024}).rename('dem_sd'),
  gsw.reduceResolution({reducer: ee.Reducer.mean(), maxPixels: 1024}).rename('water_occ'),
  gsw.gte(50).reduceResolution({reducer: ee.Reducer.mean(), maxPixels: 1024}).rename('water_frac50')]);

// Dynamic World 500 m fractions for three epochs (used to separate urban trees from crops, wetland, water)
var DW_EPOCHS = [[2016, 2018], [2019, 2021], [2022, 2024]];
var dwGrid = ee.Image.cat(DW_EPOCHS.map(function (p) {
  var c = DW.filterBounds(region).filter(ee.Filter.calendarRange(p[0], p[1], 'year'))
    .filter(ee.Filter.calendarRange(MONTH_START, MONTH_END, 'month'));
  var tag = '_' + p[0] + '_' + p[1];
  return c.mean()                         // aggregated to 500 m at export through the product's mean pyramids
    .rename(DW_BANDS.map(function (b) { return b + tag; }));
}));

// ============================ 8. DOWNSCALING INPUTS (1 km) AND ERA5 MONTHLY =====
var lst8 = ee.ImageCollection('MODIS/061/MYD11A2').map(lstClean);
var pMYD2 = ee.Image(ee.ImageCollection('MODIS/061/MYD11A2').first()).select('LST_Day_1km').projection();
var evi1k = ee.ImageCollection('MODIS/061/MOD13A2').map(function (img) {
  return img.select('EVI').multiply(0.0001).updateMask(img.select('SummaryQA').lte(VI_MAX_SUMMARYQA))
    .rename('evi').copyProperties(img, ['system:time_start']);
});
var pMOD13A2 = ee.Image(ee.ImageCollection('MODIS/061/MOD13A2').first()).select('EVI').projection();
var l8 = ee.ImageCollection('MODIS/061/MOD15A2H').map(function (img) {
  var qc = img.select('FparLai_QC');
  var ok = qc.bitwiseAnd(1).eq(0).and(qc.rightShift(2).bitwiseAnd(1).eq(0))
    .and(qc.rightShift(3).bitwiseAnd(3).eq(0)).and(img.select('Lai_500m').lte(100));
  return img.select('Lai_500m').multiply(0.1).rename('lai')
    .addBands(img.select('Fpar_500m').multiply(0.01).rename('fpar')).updateMask(ok)
    .copyProperties(img, ['system:time_start']);
});
var pMOD15 = ee.Image(ee.ImageCollection('MODIS/061/MOD15A2H').first()).select('Lai_500m').projection();
function to1km(img, proj) { return img.setDefaultProjection(proj).reduceResolution({reducer: ee.Reducer.mean(), maxPixels: 64}); }
var src1k = ee.Image.cat([
  pack(annualStack(function (y) { return mam(lst8, y).mean().setDefaultProjection(pMYD2); }, 'lst8_', SRC_YEARS), 100),
  pack(annualStack(function (y) { return mam(evi1k, y).mean().setDefaultProjection(pMOD13A2); }, 'evi1k_', SRC_YEARS), 10000),
  pack(annualStack(function (y) { return to1km(mam(l8, y).select('lai').mean(), pMOD15); }, 'lai1k_', SRC_YEARS), 1000),
  pack(annualStack(function (y) { return to1km(mam(l8, y).select('fpar').mean(), pMOD15); }, 'fpar1k_', SRC_YEARS), 10000),
  pack(annualStack(function (y) { return to1km(mam(ALB, y).mean(), p500); }, 'wsa1k_', SRC_YEARS), 10000)
]);
var ERAM = ee.ImageCollection('ECMWF/ERA5_LAND/MONTHLY_AGGR');
var radStack = annualStack(function (y) {
  return mam(ERAM, y).select('surface_net_solar_radiation_sum').sum().divide(92 * 86400);   // J m-2 over MAM -> W m-2
}, 'rad_', SRC_YEARS);
var dptStack = annualStack(function (y) {
  return mam(ERAM, y).select('dewpoint_temperature_2m').mean().subtract(273.15);
}, 'dpt_', SRC_YEARS);

// ============================ 9. PREVIEWS (optional) ==========================
print('ERA5-Land native grid:', eraProjInfo);
print('MCD12Q1 years:', lcNames);
print('Station buffers (features):', buffers.size());

// ============================ 10. EXPORTS =====================================
expEra(ee.Image.cat(hiMonthly), 'T01_era5_hi_monthly_3defs');          // degC; hiw/his/hix_YYYY_MM
expEra(ee.Image.cat(hiSeasMax), 'T02_era5_hiw_seasonal_max');          // degC; max of daily 12-16 BST mean HI
expEra(ee.Image.cat(metMonthly), 'T03_era5_met_monthly_synop');        // degC, degC, %, m/s at 12:00/15:00 BST
expTable(eraSites, 'T04_era5_hourly_sites_12to16BST',
  ['site', 'name', 'type', 'time_utc', 'temperature_2m', 'dewpoint_temperature_2m',
   'u_component_of_wind_10m', 'v_component_of_wind_10m']);            // K, K, m/s, m/s
expTable(dailySites, 'T05_era5_daily_aggr_sites',
  ['site', 'name', 'type', 'date', 'total_precipitation_sum', 'surface_solar_radiation_downwards_sum',
   'temperature_2m_max', 'u_component_of_wind_10m', 'v_component_of_wind_10m']);   // m, J m-2, K, m/s
expTable(lstStn, 'T06_modis_lst_daily_stations', ['site', 'name', 'date', 'sensor', 'lst', 'qc', 'view_time_h']);
expTable(bufferAnnualFC, 'T07_station_buffers_annual',
  ['site', 'name', 'radius_m', 'year', 'modis_evi', 'modis_ndvi', 'lai', 'fpar', 'ufill', 'lvalid',
   'ls_evi', 'ls_ndvi', 'ls_nobs'].concat(DW_BANDS));
expTable(bufferStaticFC, 'T08_station_buffers_static',
  ['site', 'name', 'radius_m'].concat(GHSL_EPOCHS.map(function (e) { return 'built_' + e; }))
    .concat(['bheight_2018', 'water_occ', 'water_frac50', 'dem']).concat(LCZ_K.map(function (k) { return 'lcz_' + k; })));

exp500(pack(lstStack, 100),                          'T09_lst_aqua_mam_x100');
exp500(lstN.toInt16(),                               'T10_lst_aqua_nobs_mam');
exp500(pack(annualStack(viAnnual('EVI'), 'evi_'), 10000),   'T11_evi_mam_x10000');
exp500(pack(annualStack(viAnnual('NDVI'), 'ndvi_'), 10000), 'T12_ndvi_mam_x10000');
exp500(pack(annualStack(laiAnnual('lai'), 'lai_'), 1000),   'T13_lai_mam_x1000');
exp500(pack(annualStack(laiAnnual('fpar'), 'fpar_'), 10000),'T14_fpar_mam_x10000');
exp500(pack(annualStack(function (y) { return mam(laiCol, y).select('ufill').mean().setDefaultProjection(p500); }, 'ufill_'), 10000),
                                                     'T15_lai_urbanfill_frac_x10000');
exp500(pack(annualStack(function (y) { return mam(ALB, y).mean().setDefaultProjection(p500).resample('bilinear'); }, 'wsa_'), 10000),
                                                     'T16_wsa_mam_x10000');
exp500(lcStack.unmask(0).toInt16(),                  'T17_mcd12q1_lc_type1');
exp500(ntlvStack.toFloat(),                          'T18_ntl_viirs_annual');
exp500(ntlhStack.toFloat(),                          'T19_ntl_harmonized_annual');
exp500(wpStack.toFloat(),                            'T20_worldpop_per500m');
exp500(ghslGrid.toFloat(),                           'T21_ghsl_built_pop_height');
exp500(pack(lczGrid, 10000),                         'T22_lcz_fractions_x10000');
exp500(terrainWater.toFloat(),                       'T23_terrain_water');
exp500(pack(dwGrid, 10000),                          'T24_dynamicworld_3epochs_x10000');
exp500(ee.Image.pixelCoordinates(ee.Projection(CRS).atScale(RES)).toInt32(), 'T25_grid_template');
Export.image.toDrive({image: src1k, description: 'T26_source_products_1km_2003_2020', folder: FOLDER,
  fileNamePrefix: 'T26_source_products_1km_2003_2020', region: region, crs: CRS, crsTransform: T1000,
  maxPixels: 1e10, fileFormat: 'GeoTIFF', formatOptions: {cloudOptimized: true}});
expEra(ee.Image.cat([radStack, dptStack]), 'T27_era5_monthly_rad_dpt_2003_2020');
