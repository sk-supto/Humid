/**** 05 Global break-even margin: afternoon climatology at urban centres
 * Purpose : for every 0.1-degree ERA5-Land cell containing an urban centre, export the 1991-2020 monthly mean
 *           2 m air temperature and dew point at the UTC hour nearest 15:00 local solar time.
 *           Python then computes the break-even dew-point excess for the hottest months of each cell.
 * Sources : ECMWF/ERA5_LAND/MONTHLY_BY_HOUR (Munoz-Sabater et al., 2021), bands temperature_2m, dewpoint_temperature_2m (K);
 *           JRC/GHSL/P2023A/GHS_SMOD (degree of urbanisation, class 30 = urban centre, epoch 2020; Pesaresi et al., 2024).
 * Output  : one CSV task "T30_global_urban_afternoon_climatology" in the Drive folder below.
 ****/
var FOLDER = 'BD_humidheat_exports';
var YEARS = ee.Filter.calendarRange(1991, 2020, 'year');
var era = ee.ImageCollection('ECMWF/ERA5_LAND/MONTHLY_BY_HOUR').filter(YEARS)
  .select(['temperature_2m', 'dewpoint_temperature_2m']);
var proj = era.first().projection();                       // native 0.1-degree grid

// UTC hour nearest 15:00 local solar time for each pixel: round(15 - lon/15) mod 24
var lon = ee.Image.pixelLonLat().select('longitude');
var hourIdx = ee.Image(15).subtract(lon.divide(15)).round().mod(24).add(24).mod(24).toInt().reproject(proj);

// Urban-centre cells: fraction of 1 km GHS-SMOD pixels classed 30 within each 0.1-degree cell
var smod = ee.Image('JRC/GHSL/P2023A/GHS_SMOD/2020').select('smod_code');
var urbanFrac = smod.eq(30).reduceResolution({reducer: ee.Reducer.mean(), maxPixels: 1024}).reproject(proj);
var urbanMask = urbanFrac.gt(0.1);

// For each month: mosaic the hour-specific climatological mean selected per pixel
function monthImage(m) {
  m = ee.Number(m);
  var perHour = ee.List.sequence(0, 23).map(function (h) {
    h = ee.Number(h);
    var img = era.filter(ee.Filter.calendarRange(m, m, 'month')).filter(ee.Filter.eq('hour', h)).mean();
    return img.updateMask(hourIdx.eq(h));
  });
  var mo = ee.ImageCollection.fromImages(perHour).mosaic().subtract(273.15);
  var tag = ee.String('m').cat(m.format('%02d'));
  return mo.rename([tag.cat('_T'), tag.cat('_Td')]);
}
var stack = ee.ImageCollection.fromImages(ee.List.sequence(1, 12).map(monthImage)).toBands()
  .regexpRename('^[0-9]+_', '');
stack = stack.addBands(urbanFrac.rename('urban_frac')).updateMask(urbanMask);

// Sample every urban cell between 40 S and 55 N as points (one row per cell)
var region = ee.Geometry.Rectangle([-180, -40, 180, 55], null, false);
var samples = stack.sample({region: region, projection: proj, scale: 11132, geometries: true, tileScale: 8});
samples = samples.map(function (f) {
  var c = f.geometry().coordinates();
  return f.set({lon: c.get(0), lat: c.get(1)});
});
Export.table.toDrive({collection: samples, description: 'T30_global_urban_afternoon_climatology',
  folder: FOLDER, fileFormat: 'CSV'});
// HOW TO RUN: paste into the Code Editor, Run, then start the task T30 in the Tasks tab. Return the CSV.
// Note: the property name 'hour' on MONTHLY_BY_HOUR images must be checked in the catalogue; if absent,
// derive it with ee.Date(img.get('system:time_start')).get('hour').
