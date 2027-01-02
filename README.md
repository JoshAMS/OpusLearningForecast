# Measured weather, day by day

What stations measured, kept by the runs of OpusLearningForecast to test changes of the model on past days. Days are UTC.

* `stations/YYYY-MM-DD.xz`: about 3,400 airport stations in and around the United States, every hour (from NOAA's public observation files).
* `page/YYYY-MM-DD.xz`: the hourly reports and radar pictures that were on the forecast page, one JSON record a line.
* `forecasts/rapid`: what every OLF-Rapid run said at these stations (temperature, dew point, wind, pressure, rain, snow, cloud, warmth of the ground and a mile up, and what learned corrections added), one record for each strip, named after the day the run started. `atstations.unpack(record)` opens one.
* `forecasts/world`, `forecasts/twoweeks`: the long runs at 860 places of the world.
* `storms`: the storm boxes. `said` what each box forecast, `seen` what the radar network then saw on the same grid (`stormcheck.unpk` opens both), `checks` the comparison hour by hour, `full` boxes with strong storms with every detail, `reports` the storm reports of the Storm Prediction Center and whether a box was running there, `picks` what each hour chose and why (quiet hours too), `where` strong storms of the whole country hour by hour, in a box or not.
* `checks`: for each day the misses of OLF-Rapid, sorted by region, part of the day, hours ahead and situation (calm, windy, ridge, valley, snow, clear, cloudy, inversion, wet). `atstations.load`, `atstations.patterns`.

Both are xz files. To read them in Python: `from library import stations, page`, then `stations('2026-12-28')` gives {hour: table} with the columns lat, lon, height (m), temperature, dew point (C), wind to the east and north (m/s), sea-level pressure, altimeter (mb), rain in the hour before (mm), weather code, minutes from the hour; missing values are nan.
