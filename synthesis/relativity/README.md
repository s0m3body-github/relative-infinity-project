# Hajduch and observed relativity

These five historical comparisons document where earlier finite rules agree with measured clocks, rays and orbits. The current material-clock study starts from its own work rule. [Five-experiment comparison](hajduch_einstein_measurements.md) · [Evidence and uncertainties](five_component_relativity_evidence.md) · [Material clock](../../foundations/local_dynamics/contact_clock/README.md)

The shared matter–geometry programme also asks what energy from a collision contributes to rest mass and weight. The current hydrogen study distinguishes the measured photon record from the assumed transport of that internal energy in gravity. [Matter and gravity handoff](../../foundations/five_dimensional_model/five_dimensional_process_model.md#research-handoff) · [Working project checkpoint](../../repo/continuity/README.md)

The public article and its short preface introduce the compiled project paper. Its source ZIP captures the research at the time of that edition. The working studies are listed in the [project research map](../../README.md). [Article](where_einstein_matches_hajduch.md) · [Preface](Hajduch_preface.txt) · [Collected paper](Hajduch_Finite_Gravity_and_Local_Time.pdf) · [Edition source archive](Hajduch_project_sources.zip)

The [editable book](book.typ) typesets that edition and uses the original model illustration and clock plot from their study directories. To reproduce the typeset pages and restore the paper's source attachment, run these commands from the project root. The output goes into the project's build directory.

```sh
mkdir -p build
typst compile --root . synthesis/relativity/book.typ build/gravity-pages.pdf
qpdf build/gravity-pages.pdf --add-attachment synthesis/relativity/Hajduch_project_sources.zip --mimetype=application/zip -- build/gravity-with-sources.pdf
```
