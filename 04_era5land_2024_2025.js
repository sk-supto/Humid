/**
 * ERA5-Land for 2024-2025.
 * T31_era5land_hourly_sites_2024_2025  hourly 06-10 UTC, March-May 2024 and 2025, 55 sites. Masked pixels are written
 *     as -9999, so that a masked image can be told from a missing one.
 * T32_era5land_daily_sites_2015_2025   daily maximum temperature, mean and maximum dew point, March-May 2015-2025, 55 sites.
 * Run in the Earth Engine Code Editor, then start both tasks.
 */
var FOLDER = 'BD_HumidHeat_GEE';
var SITES = [
  ['418500-99999', 'TETULIA PANCHAGOR', 'station', 26.350, 88.600],
  ['418520-99999', 'THAKURGAON', 'station', 26.017, 88.400],
  ['418560-99999', 'RAJSHAHI', 'station', 24.383, 88.600],
  ['418580-99999', 'SAIDPUR', 'station', 25.750, 88.917],
  ['418590-99999', 'RANGPUR', 'station', 25.733, 89.233],
  ['418621-99999', 'RAJARHAT KURIGRAM', 'station', 25.800, 89.550],
  ['418630-99999', 'DINAJPUR', 'station', 25.650, 88.683],
  ['418830-99999', 'BOGRA', 'station', 24.850, 89.367],
  ['418860-99999', 'MYMENSINGH', 'station', 24.717, 90.433],
  ['418900-99999', 'SYLHET A.P.', 'station', 24.967, 91.883],
  ['418910-99999', 'OSMANI INTL SYLHET', 'station', 24.963, 91.867],
  ['418950-99999', 'SHAH MOKHDUM', 'station', 24.437, 88.617],
  ['418980-99999', 'SERAJGONJ', 'station', 24.450, 89.700],
  ['419070-99999', 'ISHURDI', 'station', 24.153, 89.049],
  ['419090-99999', 'TANGAIL', 'station', 24.250, 89.933],
  ['419150-99999', 'SRIMANGAL', 'station', 24.300, 91.733],
  ['419210-99999', 'JOYDEVPUR', 'station', 23.983, 90.417],
  ['419220-99999', 'HAZRAT SHAHJALAL INTL', 'station', 23.843, 90.398],
  ['419230-99999', 'TEJGAON', 'station', 23.779, 90.383],
  ['419260-99999', 'CHUADANGA', 'station', 23.650, 88.817],
  ['419290-99999', 'FARIDPUR', 'station', 23.600, 89.850],
  ['419330-99999', 'COMILLA', 'station', 23.433, 91.183],
  ['419360-99999', 'JASHORE', 'station', 23.184, 89.161],
  ['419390-99999', 'MADARIPUR', 'station', 23.167, 90.183],
  ['419410-99999', 'CHANDPUR', 'station', 23.267, 90.700],
  ['419430-99999', 'FENI', 'station', 23.033, 91.417],
  ['419460-99999', 'SATKHIRA', 'station', 22.717, 89.083],
  ['419470-99999', 'KHULNA', 'station', 22.783, 89.533],
  ['419500-99999', 'BARISAL', 'station', 22.750, 90.367],
  ['419510-99999', 'BHOLA', 'station', 22.683, 90.650],
  ['419530-99999', 'MAIJDICOURT', 'station', 22.867, 91.100],
  ['419580-99999', 'MONGLA', 'station', 22.600, 89.500],
  ['419600-99999', 'PATUAKHALI', 'station', 22.333, 90.333],
  ['419630-99999', 'HATIA', 'station', 22.433, 91.100],
  ['419640-99999', 'SANDWIP', 'station', 22.483, 91.433],
  ['419650-99999', 'SITAKUNDU', 'station', 22.583, 91.700],
  ['419660-99999', 'RANGAMATI', 'station', 22.533, 92.200],
  ['419770-99999', 'CHITTAGONG AMBAGAN', 'station', 22.350, 91.817],
  ['419780-99999', 'SHAH AMANAT INTL', 'station', 22.250, 91.813],
  ['419840-99999', 'KHEPUPARA', 'station', 21.983, 90.233],
  ['419890-99999', 'KUTUBDIA', 'station', 21.817, 91.850],
  ['419920-99999', 'COXS BAZAR', 'station', 21.452, 91.964],
  ['419980-99999', 'TEKNAF', 'station', 20.867, 92.300],
  ['Chattogram', 'Chattogram', 'city', 22.3431, 91.8099],
  ['Cumilla', 'Cumilla', 'city', 23.4359, 91.1888],
  ['Dhaka North', 'Dhaka North', 'city', 23.8201, 90.4118],
  ['Dhaka South', 'Dhaka South', 'city', 23.7266, 90.4298],
  ['Gazipur', 'Gazipur', 'city', 23.9894, 90.3548],
  ['Narayanganj', 'Narayanganj', 'city', 23.6412, 90.5163],
  ['Khulna', 'Khulna', 'city', 22.8379, 89.5356],
  ['Rajshahi', 'Rajshahi', 'city', 24.3833, 88.6221],
  ['Barishal', 'Barishal', 'city', 22.6999, 90.349],
  ['Mymensingh', 'Mymensingh', 'city', 24.7433, 90.4085],
  ['Rangpur', 'Rangpur', 'city', 25.7507, 89.2289],
  ['Sylhet', 'Sylhet', 'city', 24.8931, 91.8718]
];
var fc = ee.FeatureCollection(SITES.map(function (s) {
  return ee.Feature(ee.Geometry.Point([s[4], s[3]]), {site: s[0], name: s[1], type: s[2]});
}));
var H = ee.ImageCollection('ECMWF/ERA5_LAND/HOURLY');
var B = ['temperature_2m', 'dewpoint_temperature_2m', 'u_component_of_wind_10m', 'v_component_of_wind_10m'];

// ---------- T31: hourly 06-10 UTC, 2024-2025 ----------
function hourly(y) {
  return H.filterDate(y + '-03-01', y + '-06-01').filter(ee.Filter.calendarRange(6, 10, 'hour')).select(B);
}
var t31 = hourly(2024).merge(hourly(2025)).map(function (img) {
  return img.unmask(-9999).sampleRegions({collection: fc, scale: 11132, geometries: false})
    .map(function (f) { return f.set('time_utc', img.date().format('YYYY-MM-dd HH')); });
}).flatten();
Export.table.toDrive({collection: t31, description: 'T31_era5land_hourly_sites_2024_2025', folder: FOLDER,
  fileFormat: 'CSV', selectors: ['site', 'name', 'type', 'time_utc'].concat(B)});

// ---------- T32: daily fields 2015-2025 ----------
var D = ee.ImageCollection('ECMWF/ERA5_LAND/DAILY_AGGR').filterDate('2015-03-01', '2025-06-01')
  .filter(ee.Filter.calendarRange(3, 5, 'month'))
  .select(['temperature_2m_max', 'dewpoint_temperature_2m', 'dewpoint_temperature_2m_max']);
var t32 = D.map(function (img) {
  return img.sampleRegions({collection: fc, scale: 11132, geometries: false})
    .map(function (f) { return f.set('date', img.date().format('YYYY-MM-dd')); });
}).flatten();
Export.table.toDrive({collection: t32, description: 'T32_era5land_daily_sites_2015_2025', folder: FOLDER,
  fileFormat: 'CSV', selectors: ['site', 'name', 'type', 'date', 'temperature_2m_max', 'dewpoint_temperature_2m',
                                 'dewpoint_temperature_2m_max']});
