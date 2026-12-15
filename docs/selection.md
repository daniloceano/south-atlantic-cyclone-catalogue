# Selection rule

Decided by Danilo Couto de Souza on 2026-12-15 (front CM-04 of the monitor project).
Parameters: [`config/selection.yaml`](../config/selection.yaml). Code:
[`src/sacatalogue/masks.py`](../src/sacatalogue/masks.py),
[`src/sacatalogue/select.py`](../src/sacatalogue/select.py).

## Criteria

A track is **selected** when `genesis_on_continent OR touches_south_atlantic`.

| Flag | Definition |
|---|---|
| `genesis_on_continent` | The first track point (earliest time) lies inside the South American continent: the union of Natural Earth 1:50m admin-0 polygons whose `CONTINENT` is `South America` (includes coastal islands and the Falkland/Malvinas Islands). |
| `touches_south_atlantic` | At least one track point is over the South Atlantic (below). |

## South Atlantic

An ocean point (not inside Natural Earth 1:50m land) with:

- latitude from 60°S to the Equator (inclusive), and
- longitude up to 20°E (Cape Agulhas meridian), and
- either longitude ≥ 67.27°W (Cape Horn meridian), **or** latitude north of 55.98°S,
  longitude ≥ 70°W and South American land to its west on the same latitude.

The last clause keeps the Argentine shelf west of the Cape Horn meridian (e.g. Golfo San
Jorge) while excluding the Pacific and the Drake Passage west of Cape Horn.

## Notes

- Longitudes are normalised to −180..180 before testing (TRACK writes 0..360).
- Points exactly on a polygon edge count as inside.
- The 1:50m coastline is coarse at the scale of fjords and channels; around Tierra del
  Fuego a handful of points can fall either way. This does not change the selection of
  a track that also crosses the open basin.
- Tests with reference points: [`tests/test_masks.py`](../tests/test_masks.py).
