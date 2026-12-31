# Native source tree

Build from the repository root with the [Makefile](../Makefile). The workers share headers. The [source mapping](../scripts/sources.json) reconstructs the original include paths under `build/tree/source/` so repeated headers have a single tracked copy.

| Target | Role |
| --- | --- |
| `c3` | Proposed layout and single-product controls, including the standard-key GL adaptation |
| `mon_gl` | Real order-256 native comparison |
| `mon_stage` | Classical early/late switching control |
| `mon_chain` | Two proposed chain layouts |
| `mon_lhj` | Full-width chain control |
| `c1` | Client-side and server-side alignment |
| `park` | Coefficient-packing control |

See the [method guide](../docs/methods.md) for the link between argument vectors and paper labels. All seven measurement targets use the recorded source inputs. The separate smoke-test entry point is under [extras](../extras/tests/).
