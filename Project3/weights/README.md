# Component weights and loading

From the repository root, run the model with ESP’s Python 3.12.10.

```zsh
python3 Project3/weights/weights_model.py
```

The script opens `geometry/transport.csm` in a temporary pyCAPS problem. It writes a [component weight statement](results/weight_statement.csv) and [pie chart](results/component_weights.png), a [CG envelope table](results/cg_envelope.csv) and [plot](results/cg_envelope.png), and an [input record](results/inputs.json) with the CSM checksum. The [model](weights_model.py) exposes `read_geometry`, `estimate_empty`, and `loading_envelope` for use in sizing. The `--csm` option accepts variants of the working CSM that export the same parameters and body groups. The archived historical CSM predates the weights interface.

## Baseline result

| Quantity | Result |
| --- | ---: |
| Basic empty mass | 33.69 t |
| Operating empty mass | 34.76 t |
| Operating empty CG | 17.54 m aft of nose, 25.9% MAC |
| Passenger design payload | 18.34 t |
| Zero-fuel mass with 175 passengers | 53.10 t |
| Assumed usable fuel capacity | 21.00 t |
| Gross mass with 175 passengers and 21 t assumed fuel | 74.10 t |
| Calculated loading bounds with the assumed fuel input | 0.6–67.2% MAC |

The calculated empty mass is about 22% below the 44.3 t A320neo and 44.7 t 737-8 values used in the market comparison study. The gap remains unresolved and the result carries no calibration or contingency mass. At a benchmark-scale 44.3 t operating empty mass, the same 81 t takeoff limit and 18.34 t passenger payload would leave 18.36 t for fuel. The comparison shows how strongly the first-pass empty mass affects the fuel margin. [Aircraft Commerce, issue 137, p. 19](https://www.aircraft-commerce.com/wp-content/uploads/aircraft-commerce-docs/General%20Articles/2021/137_FLTOPS.pdf#page=2)

## Methods and assumptions

- **Geometry and stations.** ESP supplies the planform, tail arms, gear lengths and stations, seat rows, baggage stations, and fuel arms. EGADS measures fuselage and outer cowl wetted area, tail intersection width, and solid centroids through pyCAPS. The nacelle area excludes the duct lining by checking face normals. The engine CG is an independent installation assumption at 45% of nacelle length. Solid centroids are proxies for other component stations. Systems and crew stations are approximate. The fuselage pressure volume uses the modeled bulkhead spacing and a 0.90 cylindrical volume factor.
- **Raymer correlations.** The model uses the cargo/transport correlations in *Aircraft Design: A Conceptual Approach*, §15.3.2, pp. 574–575, converting to the stated British units at the equation boundary. It uses 81 t design takeoff mass, 69 t design landing mass, 65 t assumed maximum zero-fuel mass, 3.75 ultimate flight load factor, 4.50 ultimate landing load factor, and 112 kt assumed landing stall speed. The baseline assumes a trimmable horizontal stabilizer, conventional vertical tail, wing-mounted main gear, two side baggage doors, and two pylon-mounted engines with reversers. Control-surface areas come from explicit planform fractions. Pitch and yaw radii of gyration use Raymer’s tail-arm approximations. See *Weight Closure & Sizing* (L14–15, slides 14–16 and 22–27).
- **Installed equipment.** The 2,990 kg per engine is a LEAP-1A G01 basic-engine mass with fluids and equipment. The starter is included in the reference engine type design. Raymer’s nacelle group covers the external installation and pylon. The passenger baggage allowance serves as the cargo input to the furnishings correlation. Passenger seats are added separately at 22 kg premium and 13 kg economy, and operating empty includes six crew and 500 kg of cabin service supplies. The model uses Raymer equations 15.25–15.32 and 15.34–15.44. It accounts separately for the reference propulsion and cabin items. [EASA.E.110 type certificate data sheet, pp. 6–7](https://www.easa.europa.eu/en/downloads/20086/en#page=7)
- **Loading limits.** At each sampled gross mass, the envelope considers all feasible passenger counts with passengers loaded from either end and checked bags assigned to either hold first. Each hold has a provisional 1.8 t allocation. Fuel occupies the wing tanks first on loading, with the center tank holding 20% of the assumed capacity. The calculation covers mass-limited loading extremes, including deliberately uneven partial loads. The plotted region does not establish acceptable stability, trim, gear loading, or dispatch CG limits. The standalone 21 t assumption exceeds the selected wing's CAD usable-fuel upper bound of 18.48 t at 800 kg/m³. The [mission sizing model](../sizing/README.md) uses the measured tank volumes and the computed mission fuel. See the [packaging results](../geometry/geometry.md#internal-arrangement-and-ground-clearance) and *Weight Closure & Sizing* (L14–15, slides 7–9 and 17–19).
