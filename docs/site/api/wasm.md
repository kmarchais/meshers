---
icon: lucide/globe
---

# WebAssembly for the mesh explorer

The [mesh explorer](../index.md) runs the Rust volume mesher in a browser worker. Its WebAssembly interface ships with the documentation and can change with the explorer. Use the [Python](python.md) or [Rust](rust.md) API for custom fields and volume connectivity.

## Generate a periodic sheet

Instantiate the [explorer module](../assets/playground/meshers.wasm) in a worker. Pass its `instance.exports` to this function.

```javascript
function generateGyroid(core) {
  const ptr = core.generate(0, 10, 0.5);
  const bytes = new Uint8Array(core.memory.buffer, ptr, core.response_length());
  const mesh = JSON.parse(new TextDecoder().decode(bytes));
  if (mesh.error) throw new Error(mesh.error);
  return mesh;
}
```

| Argument | Accepted values |
| --- | --- |
| `field` | `0` gyroid, `1` Schwarz P, `2` Diamond (Schwarz D), `3` graded gyroid, `4` Schoen I-WP, `5` wave, `6` spherical shell, `7` tube, `8` toroidal shell |
| `cells` | Integer from 6 to 16 on each axis |
| `width` | Band half-width from 0.3 to 0.8 in field units |

| Preset | Periodic axes | Field scaling in the unit box |
| --- | --- | --- |
| Gyroid, Schwarz P, Diamond | x, y, z | One period per axis |
| Graded gyroid | y, z | Divide the gyroid by `0.55 + 0.9x` |
| I-WP | x, y, z | Half the [Schoen I-WP expression](https://github.com/3MAH/microgen/blob/main/microgen/shape/surface_functions.py) |
| Wave | x, y | Six times the vertical offset from the sheet |
| Sphere, tube | None for sphere, z for tube | Six times the signed distance from radius 0.32 |
| Torus | None | Twelve times the signed distance from a torus with radii 0.28 and 0.12 |

These presets belong to the explorer. For Python's built-in fields, see the [Python API](python.md).

The depth slider clips only the displayed boundary. It never removes tetrahedra from the result. The explorer uses a geometry tolerance of 0.05 and two optimization passes.

## Read the result

| JSON fields | Meaning |
| --- | --- |
| `points`, `faces`, `tags` | 3D node coordinates, zero-based boundary triangles, and one boundary tag per triangle |
| `tets` | Number of volume tetrahedra |
| `minQuality`, `minAngle` | Minimum [tetrahedron shape quality](../quality.md) and smallest boundary triangle angle in degrees |
| `error` | On rejection, the response contains an error message in place of mesh data |

The module owns the response buffer. Decode it before the next call to `generate` reuses it. The explorer terminates the worker after each result and enforces a five-second generation timeout. The module caps linear memory at 32 MiB.
