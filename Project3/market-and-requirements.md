# Project 3 market study and preliminary requirements

## Target market

Design a 175-seat single-aisle transport for short- and medium-haul airline service, with enough range for transcontinental missions. The direct benchmarks are the Boeing 737-8 and Airbus A320neo. Southwest’s 175-seat 737 MAX 8 and easyJet’s 186-seat A320neo show how airlines use this size class. A 175-seat baseline fits both manufacturers’ typical two-class seating ranges and gives the study a concrete cabin and payload to size. [Southwest seating specifications](https://support.southwest.com/helpcenter/article/airplane-specifications) · [easyJet fleet guide](https://www.easyjet.com/en/traveller/best-of-europe/what-planes-does-easyjet-use)

The addressable segment includes both growth and replacement demand. Boeing forecasts a global single-aisle fleet of more than 36,000 aircraft by 2045. Airbus’s 2025 forecast projects 34,250 deliveries in its typically single-aisle category over 2025–2044. The forecasts measure fleet size and deliveries respectively. They establish the scale of the broader segment. [Boeing Commercial Market Outlook 2026–2045](https://www.boeing.com/content/theboeingcompany/us/en/commercial/market/commercial-market-outlook.html) · [Airbus Global Market Forecast 2025–2044](https://www.airbus.com/sites/default/files/2025-06/Summary%20GMF%202025-44.pdf)

| Published characteristic | Boeing 737-8 | Airbus A320neo |
| --- | ---: | ---: |
| Typical two-class seating | 160–180 | 150–180 |
| Advertised range | Up to 3,500 nmi | 3,400 nmi |
| Wingspan | 35.9 m | 35.8 m |
| Published maximum takeoff mass | 82.64 t | 79.00 t |

Use the advertised ranges to set the scale of the design mission. Compare payload–range separately using the payload, weight variant, and reserve assumptions associated with each curve. [Boeing 737 MAX specifications](https://www.boeing.com/commercial/737max.html) · [Airbus A320neo specifications](https://www.aircraft.airbus.com/en/aircraft/a320-family/a320neo)

## Requirements for initial sizing

| Requirement | Proposed value and verification basis |
| --- | --- |
| Seating and design payload | Accommodate 175 passengers in a single aisle, plus crew. Carry **18.34 t** of passenger payload, using 104.8 kg per passenger including bags. Account for crew separately. Credit zero revenue freight on the design mission. The mass assumption matches the 231 lb per passenger used in the comparison study. |
| Design range | Fly **at least 3,300 nmi** with the full 18.34 t passenger payload in ISA still air. Include the primary mission, fuel for a modeled 100 nmi alternate, and 45 minutes at normal cruise fuel consumption. The alternate distance is a project assumption and the reserve structure follows the U.S. domestic dispatch case. Evaluate 3,500 nmi at the same payload as a stretch objective. |
| Cruise | Sustain **Mach 0.78** in level, trimmed cruise at FL350 at the design mission’s top-of-climb mass under ISA conditions. Use step climbs as feasible. Mach 0.78 is the published A320neo cruise reference. Evaluate Mach 0.76–0.80 and wing sweep and thickness in the transonic trade study. |
| Takeoff field | **At most 2,300 m** at design MTOW, sea-level ISA, on a dry, level runway with zero wind and no clearway or stopway credit. Evaluate accelerate-stop and the greater of engine-out distance to 35 ft and 115% of all-engines-operating distance to 35 ft. Check at least **2.4%** second-segment climb at V2 with one engine inoperative for the twin-engine baseline. |
| Landing field | **At most 1,800 m** at design MLW, sea-level ISA, on a dry, level runway with zero wind. Use the modeled distance from 50 ft to a full stop divided by 0.60 for the domestic dispatch comparison. This gives a 1,080 m unfactored distance target. |
| Airport envelope | Keep wingspan **below 118 ft** and tail height **below 45 ft** to stay within the upper dimensional bounds of FAA Airplane Design Group III. |

The fuel reserve basis and field limits are preliminary sizing inputs. The runway limits are project targets to check against the manufacturer planning charts at comparable engine ratings, weights, elevations, temperatures, and configurations. Include an ISA+15 °C and elevated-field sensitivity to show the payload or runway penalty. Use the manufacturer maximum weights as benchmarks during closure. [Aircraft Commerce, issue 137, pp. 20–23](https://www.aircraft-commerce.com/wp-content/uploads/aircraft-commerce-docs/General%20Articles/2021/137_FLTOPS.pdf) · [EUROCONTROL A320neo performance](https://learningzone.eurocontrol.int/Ilp/Customs/ATCPFDB/details.aspx?ICAO=A20N) · [Boeing 737 MAX airport planning manual, §§3.2–3.4](https://www.boeing.com/content/dam/boeing/v2/airports/acaps/737MAX_RevK.pdf?pubDate=20261113) · [Airbus A320 airport planning manual, §§3-3 and 3-4](https://www.aircraft.airbus.com/sites/g/files/jlcbta126/files/2024-06/AC_A320_0624.pdf) · [14 CFR Part 25 performance definitions](https://www.govinfo.gov/content/pkg/CFR-2026-title14-vol1/xhtml/CFR-2026-title14-vol1-part25.html) · [14 CFR §121.195 landing limitations](https://www.govinfo.gov/content/pkg/CFR-2025-title14-vol3/pdf/CFR-2025-title14-vol3-sec121-195.pdf) · [14 CFR §121.639 domestic fuel supply](https://www.govinfo.gov/content/pkg/CFR-2026-title14-vol3/xhtml/CFR-2026-title14-vol3-part121-subpartU.html) · [FAA Airport Design, §1.6.2](https://www.faa.gov/documentLibrary/media/Advisory_Circular/AC-150-5300-13B-Airport-Design-Chg1-w-errata.pdf#page=37)

## Fuel competitiveness

Use a **5% reduction in block fuel at matched payload and route conditions** versus the better incumbent as the design objective on the primary comparison mission, BOS–MIA. The published analysis used flight-planning estimates with 150 passengers, approximately 15.72 t of payload, and 20 minutes of taxi out plus 10 minutes of taxi in. Run the Project 3 design at that payload with the same route, winds or equivalent still-air distance, reserve basis, and taxi assumptions. Report total block fuel and fuel per available seat-distance with the actual installed seating stated for each case. Track block time alongside fuel so any schedule penalty is visible. [Aircraft Commerce, issue 137, pp. 20–23](https://www.aircraft-commerce.com/wp-content/uploads/aircraft-commerce-docs/General%20Articles/2021/137_FLTOPS.pdf#page=6)

| Comparison mission | Equivalent still-air distance | 737-8 block fuel | A320neo block fuel |
| --- | ---: | ---: | ---: |
| BOS–CVG | 831–832 nmi | 1,500 US gal | 1,454 US gal |
| BOS–MIA | 1,272 nmi | 2,154 US gal | 2,115 US gal |
| BOS–SEA | 2,517 nmi | 4,218 US gal | 4,182 US gal |

The 5% objective corresponds to about **2,009 US gal** on the matched BOS–MIA case. Use the other two routes to check whether the result holds across stage lengths. Show the payload–range curve, including the full-passenger-payload point, alongside the airport performance and fuel results. A model result near the objective should be interpreted with sensitivity to drag and thrust-specific fuel consumption. [Aircraft Commerce, issue 137, p. 23](https://www.aircraft-commerce.com/wp-content/uploads/aircraft-commerce-docs/General%20Articles/2021/137_FLTOPS.pdf#page=6)

The requirements and design objective follow *The Aircraft Industry, Markets, and Requirements* (L1, slides 35–39 and 43–48). The comparison and sizing cases use *Aircraft Performance* (L4–5, slides 48–49 and 64–76) and *Subsonic Transport Aircraft: Design, Regulation, and Cost* (L25–26, slides 3–5, 23–28, and 51–53).
