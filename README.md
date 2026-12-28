# OpusLearningForecast
A weather model powered by Opus that learns, run after run. Short term hourly runs and long term runs every 4 hours.


## Where things are

- **[Branch `runs`](../../tree/runs)**: the forecasts. Every run saves itself there: the long runs at 1:12, 5:12 and 9:12 AM and PM Eastern, and OLF-Rapid every hour at :32. Older runs stay as long as they stay on the forecast page.
- **`model/`**: the code of the model. `all.py` makes a long run, `rapid.py` the hourly 3-mile run of the United States.
- **`page/`**: the code of the forecast page. A working copy with its data is on the branch `runs`.

## The parts

| Part | Area | Grid | How far |
|---|---|---|---|
| OLF-Rapid | lower 48 states | 3 miles | 25 hours |
| OLF-US | United States | 3, then 6 miles | 48 hours |
| OLF Alaska | Alaska, Bering Sea, Gulf of Alaska | 6 miles | 48 hours |
| OLF | world | 16 miles | 5 days |
| Two weeks | world | 32 miles | 14 days |

The model starts from observations (stations, ships, balloons, planes, satellites, radar), works out the weather itself, and compares each run with what happened to correct the next ones.

Rapid (3 miles, every hour) also looks at the radar pictures of the last hours and the weather satellites: it follows where the storms are heading (`model/echo.py`), sees rain that dries up before it reaches the ground, and finds dry slots (`model/vapor.py`).

Every long run is also kept in full for a month on the branch `archive`, to check it against what really happened and learn from it.

Alaska runs 45 minutes before the long runs (`model/alaska.py`): they start from what it saw, because many storms of the lower 48 begin there.

The two weeks go on from day 5 of the world run (`model/handover.py`), so that days 1 to 14 are one forecast. Day 5 travels between the machines on the small branch `hand`.
