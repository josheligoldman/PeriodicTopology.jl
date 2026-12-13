# Source notes

The initial port used the versions pinned by the CrystalTilingComplexes.jl
pipeline. The first three identifiers are Git tree hashes from its manifest.

| Source | Revision | Adapted material | License |
| --- | --- | --- | --- |
| CrystalNets.jl, Josh Goldman's fork of Lionel Zoubritzky's library | `1ad34c7390c45bac742d9aabf93ab4558341167d` | Frame selection, canonical labeling, lattice reduction and graph examples | [MIT](licenses/CrystalNets.md) |
| PeriodicGraphTransformations.jl | `b24c9a580ac35fd36a28c4774b066ff8fb3a3034` | Graph transformations and tests | [MIT](LICENSE) |
| PeriodicComplexes.jl | `f4f16fd9d9c564557f8f959bba194abbe9e3a310` | Ranked complexes, relations, embeddings, transformations and tests | [MIT](licenses/PeriodicComplexes.md) |
| CrystalTilingComplexes.jl | `4cf294f378c5f8ec9853c8ad0f7a04f9e9b018fc` | Common supercells, alignment, merging and cubic test cases | [MIT](LICENSE) |

The named example keys in the tests come from the CrystalNets topology archive.

## Optional archive comparison

Run `julia --project=. test/archive.jl path/to/keys.tsv` on a headerless file
with one net name and one canonical 3D graph string per line, separated by a
tab. This comparison uses a seeded random relabeling, integer shifts and a
basis change for every graph. It also doubles the cell for a subset.

To regenerate the initial comparison set, run the following in the original
CrystalNets environment. It selects three-letter lowercase identifiers with
3D keys shorter than 1,200 characters. The archive is external to the package.

```julia
import CrystalNets
entries = sort(collect(CrystalNets.CRYSTALNETS_ARCHIVE); by=p -> (length(first(p)), last(p)))
open("keys.tsv", "w") do io
    for (key, name) in entries
        startswith(key, "3 ") && length(key) < 1200 || continue
        occursin(r"^[a-z]{3}$", name) && println(io, name, '\t', key)
    end
end
```
