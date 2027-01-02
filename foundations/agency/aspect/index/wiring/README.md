# Published wiring diagrams used by the index studies

2 January 2027 · [Studies that use them](../README.md#measured-wiring-complexity-and-subjects)

The edge lists are not distributed here. The catalogue we took them from states no licence, and the original licences have not been checked. To rebuild them, download the five networks below from the [Netzschleuder catalogue](https://networks.skewed.de) as CSV, unpack each into its own folder and run `python3 -I convert.py DOWNLOADS .` from this folder. The converter sums parallel links and drops self-links.

| File | Catalogue entry | Source | Nodes | Links | Weight |
|---|---|---|---|---|---|
| `worm.csv` | `celegans_2019`, `hermaphrodite_chemical` | Cook et al. 2019, Nature 571, 63 | 453 | 4,841 | Sections of synaptic contact |
| `ciona.csv` | `cintestinalis` | Ryan, Lu and Meinertzhagen 2016, eLife 5, e16962 | 205 | 2,854 | Contact depth |
| `fly_larva.csv` | `fly_larva` | Winding et al. 2023, Science 379, eadd9330 | 2,956 | 110,140 | Synapses |
| `macaque47.csv` | `macaque_neural`, `cocomac47` | Kötter 2004; Honey et al. 2007 | 47 | 505 | None |
| `macaque71.csv` | `macaque_neural`, `young71` | Young 1993 | 71 | 746 | None |

**The worm file is transposed in the catalogue.** Its description says that links run from the presynaptic to the postsynaptic cell. In the file, body-wall muscles send 956 links and receive none. `worm_turned.csv` is `worm.csv` with source and target exchanged and is the file to use. [wired_results.json](../wired_results.json) used the transposed file for its worm rows; [turned_results.json](../turned_results.json) replaces them. The larval fly and the tadpole have the stated direction: sensory cells send more links than they receive.

The node files give one class per cell where the catalogue has one: the worm's seven cell classes and the fly's cell types.
