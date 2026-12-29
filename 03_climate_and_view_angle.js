/**
 * Additional exports.
 * T28_era5land_monthly_climate_cities  ERA5-Land monthly mean 2 m temperature and total precipitation, 1991-2020, at the
 *     12 city reference points; used to assign the Koppen-Geiger class of each city.
 * T29_modis_view_zenith_sites  daily Aqua (MYD11A1) and Terra (MOD11A1) daytime view zenith angle, March-May 2003-2024, at
 *     the 43 stations and the 74 cells of the 37 neighbourhood pairs.
 * Run in the Earth Engine Code Editor, then start both tasks.
 */
var FOLDER = 'BD_HumidHeat_GEE';

// ---------- T28: monthly climate 1991-2020 at the 12 city points ----------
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
var cityFc = ee.FeatureCollection(CITIES.map(function (c) {
  return ee.Feature(ee.Geometry.Point([c[2], c[1]]), {city: c[0]});
}));
var monthly = ee.ImageCollection('ECMWF/ERA5_LAND/MONTHLY_AGGR')
  .filterDate('1991-01-01', '2021-01-01')
  .select(['temperature_2m', 'total_precipitation_sum']);
var t28 = monthly.map(function (img) {
  return img.reduceRegions({collection: cityFc, reducer: ee.Reducer.first(),
                            crs: img.select(0).projection()})
    .map(function (f) { return f.set('ym', img.date().format('YYYY-MM')).setGeometry(null); });
}).flatten();
Export.table.toDrive({collection: t28, description: 'T28_era5land_monthly_climate_cities', folder: FOLDER,
  fileFormat: 'CSV', selectors: ['city', 'ym', 'temperature_2m', 'total_precipitation_sum']});

// ---------- T29: MODIS daytime view zenith angle at stations and pair cells ----------
// Day_view_angle: unsigned 8-bit, scale 1, offset -65 (degrees); 255 = fill.
var SITES = [
  ['418500-99999', 'station', 26.350, 88.600],
  ['418520-99999', 'station', 26.017, 88.400],
  ['418560-99999', 'station', 24.383, 88.600],
  ['418580-99999', 'station', 25.750, 88.917],
  ['418590-99999', 'station', 25.733, 89.233],
  ['418621-99999', 'station', 25.800, 89.550],
  ['418630-99999', 'station', 25.650, 88.683],
  ['418830-99999', 'station', 24.850, 89.367],
  ['418860-99999', 'station', 24.717, 90.433],
  ['418900-99999', 'station', 24.967, 91.883],
  ['418910-99999', 'station', 24.963, 91.867],
  ['418950-99999', 'station', 24.437, 88.617],
  ['418980-99999', 'station', 24.450, 89.700],
  ['419070-99999', 'station', 24.153, 89.049],
  ['419090-99999', 'station', 24.250, 89.933],
  ['419150-99999', 'station', 24.300, 91.733],
  ['419210-99999', 'station', 23.983, 90.417],
  ['419220-99999', 'station', 23.843, 90.398],
  ['419230-99999', 'station', 23.779, 90.383],
  ['419260-99999', 'station', 23.650, 88.817],
  ['419290-99999', 'station', 23.600, 89.850],
  ['419330-99999', 'station', 23.433, 91.183],
  ['419360-99999', 'station', 23.184, 89.161],
  ['419390-99999', 'station', 23.167, 90.183],
  ['419410-99999', 'station', 23.267, 90.700],
  ['419430-99999', 'station', 23.033, 91.417],
  ['419460-99999', 'station', 22.717, 89.083],
  ['419470-99999', 'station', 22.783, 89.533],
  ['419500-99999', 'station', 22.750, 90.367],
  ['419510-99999', 'station', 22.683, 90.650],
  ['419530-99999', 'station', 22.867, 91.100],
  ['419580-99999', 'station', 22.600, 89.500],
  ['419600-99999', 'station', 22.333, 90.333],
  ['419630-99999', 'station', 22.433, 91.100],
  ['419640-99999', 'station', 22.483, 91.433],
  ['419650-99999', 'station', 22.583, 91.700],
  ['419660-99999', 'station', 22.533, 92.200],
  ['419770-99999', 'station', 22.350, 91.817],
  ['419780-99999', 'station', 22.250, 91.813],
  ['419840-99999', 'station', 21.983, 90.233],
  ['419890-99999', 'station', 21.817, 91.850],
  ['419920-99999', 'station', 21.452, 91.964],
  ['419980-99999', 'station', 20.867, 92.300],
  ['c_427_527', 'paircell', 22.26373, 91.81107],
  ['c_423_524', 'paircell', 22.29054, 91.77202],
  ['c_288_334', 'paircell', 23.98995, 90.42977],
  ['c_287_333', 'paircell', 23.99881, 90.41977],
  ['c_431_514', 'paircell', 22.38143, 91.84893],
  ['c_430_517', 'paircell', 22.35426, 91.83944],
  ['c_425_528', 'paircell', 22.25455, 91.79174],
  ['c_425_523', 'paircell', 22.29971, 91.79136],
  ['c_285_355', 'paircell', 23.79997, 90.4041],
  ['c_285_360', 'paircell', 23.75486, 90.40499],
  ['c_424_521', 'paircell', 22.31771, 91.78149],
  ['c_426_521', 'paircell', 22.31785, 91.80091],
  ['c_276_338', 'paircell', 23.95184, 90.31268],
  ['c_277_334', 'paircell', 23.9881, 90.32175],
  ['c_423_518', 'paircell', 22.34473, 91.77155],
  ['c_426_518', 'paircell', 22.34495, 91.80068],
  ['c_284_352', 'paircell', 23.82688, 90.39375],
  ['c_282_356', 'paircell', 23.79045, 90.37486],
  ['c_288_342', 'paircell', 23.91777, 90.4312],
  ['c_287_345', 'paircell', 23.89053, 90.42193],
  ['c_287_347', 'paircell', 23.87249, 90.42228],
  ['c_284_347', 'paircell', 23.87199, 90.39285],
  ['c_429_512', 'paircell', 22.39935, 91.82935],
  ['c_430_515', 'paircell', 22.37233, 91.83929],
  ['c_276_337', 'paircell', 23.96086, 90.31249],
  ['c_276_332', 'paircell', 24.00598, 90.31155],
  ['c_289_361', 'paircell', 23.74649, 90.44438],
  ['c_286_365', 'paircell', 23.7099, 90.41569],
  ['c_429_513', 'paircell', 22.39032, 91.82943],
  ['c_430_516', 'paircell', 22.36329, 91.83937],
  ['c_282_358', 'paircell', 23.7724, 90.37522],
  ['c_281_360', 'paircell', 23.75419, 90.36578],
  ['c_107_288', 'paircell', 24.36416, 88.63987],
  ['c_104_288', 'paircell', 24.36331, 88.61038],
  ['c_288_344', 'paircell', 23.89972, 90.43156],
  ['c_285_344', 'paircell', 23.89923, 90.40212],
  ['c_426_527', 'paircell', 22.26366, 91.80137],
  ['c_424_523', 'paircell', 22.29964, 91.78165],
  ['c_280_474', 'paircell', 22.72534, 90.37619],
  ['c_279_478', 'paircell', 22.68908, 90.36715],
  ['c_284_333', 'paircell', 23.99831, 90.39031],
  ['c_283_334', 'paircell', 23.98912, 90.38067],
  ['c_423_519', 'paircell', 22.3357, 91.77163],
  ['c_426_520', 'paircell', 22.32688, 91.80083],
  ['c_428_511', 'paircell', 22.40832, 91.81956],
  ['c_427_514', 'paircell', 22.38115, 91.81008],
  ['c_285_249', 'paircell', 24.75636, 90.38457],
  ['c_287_249', 'paircell', 24.75671, 90.40433],
  ['c_426_528', 'paircell', 22.25462, 91.80145],
  ['c_424_524', 'paircell', 22.29061, 91.78173],
  ['c_277_336', 'paircell', 23.97006, 90.32212],
  ['c_278_332', 'paircell', 24.00632, 90.33119],
  ['c_168_134', 'paircell', 25.76799, 89.19715],
  ['c_172_135', 'paircell', 25.76002, 89.23724],
  ['c_294_368', 'paircell', 23.68412, 90.49461],
  ['c_296_367', 'paircell', 23.69346, 90.51403],
  ['c_290_253', 'paircell', 24.72113, 90.43472],
  ['c_288_250', 'paircell', 24.74786, 90.4144],
  ['c_424_519', 'paircell', 22.33577, 91.78134],
  ['c_429_519', 'paircell', 22.33613, 91.82988],
  ['c_275_337', 'paircell', 23.96069, 90.30267],
  ['c_277_333', 'paircell', 23.99713, 90.32156],
  ['c_289_362', 'paircell', 23.73746, 90.44456],
  ['c_286_364', 'paircell', 23.71893, 90.41551],
  ['c_288_352', 'paircell', 23.82753, 90.43298],
  ['c_287_356', 'paircell', 23.79128, 90.42389],
  ['c_284_356', 'paircell', 23.79078, 90.39447],
  ['c_280_359', 'paircell', 23.76305, 90.3558],
  ['c_275_333', 'paircell', 23.99678, 90.30192],
  ['c_277_332', 'paircell', 24.00615, 90.32137],
  ['c_430_513', 'paircell', 22.39039, 91.83914],
  ['c_428_516', 'paircell', 22.36315, 91.81994],
  ['c_170_137', 'paircell', 25.74148, 89.21791],
  ['c_173_137', 'paircell', 25.74225, 89.24776]
];
var siteFc = ee.FeatureCollection(SITES.map(function (s) {
  return ee.Feature(ee.Geometry.Point([s[3], s[2]]), {site: s[0], kind: s[1]});
}));
function vzaTable(colId, sensor) {
  var col = ee.ImageCollection(colId).filterDate('2003-03-01', '2024-06-01')
    .filter(ee.Filter.calendarRange(3, 5, 'month')).select(['Day_view_angle', 'Day_view_time']);
  return col.map(function (img) {
    var v = img.select('Day_view_angle').subtract(65).rename('vza')
      .addBands(img.select('Day_view_time').multiply(0.1).rename('vt'));
    return v.reduceRegions({collection: siteFc, reducer: ee.Reducer.first(),
                            crs: img.select(0).projection()})
      .filter(ee.Filter.notNull(['vza']))
      .map(function (f) {
        return f.set({date: img.date().format('YYYY-MM-dd'), sensor: sensor}).setGeometry(null);
      });
  }).flatten();
}
var t29 = vzaTable('MODIS/061/MYD11A1', 'Aqua').merge(vzaTable('MODIS/061/MOD11A1', 'Terra'));
Export.table.toDrive({collection: t29, description: 'T29_modis_view_zenith_sites', folder: FOLDER,
  fileFormat: 'CSV', selectors: ['site', 'kind', 'date', 'sensor', 'vza', 'vt']});
