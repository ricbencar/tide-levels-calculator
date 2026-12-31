# Lord Kelvin’s tide-predicting machine

*Harmonic synthesis and the accuracy of a ten-constituent reconstruction for Cascais, Portugal*

## Abstract

William Thomson’s ten-wheel tide predictor adds harmonic motions mechanically. The gearing sets the rate of each crank, its eccentricity sets the amplitude, and a single cord carries their sum to a recording pen. This study traces the British Association instrument of 1872–1873 and describes a guided-pulley reconstruction set for Cascais, Portugal. Across 105,120 five-minute samples in 2027, the pen differed from the 145-constituent Cascais station prediction by **76.89 mm RMS** in water height. For 705 high waters and 706 low waters, the mean absolute difference in timing was **11.16 minutes**. These figures compare two predictions for the same port, year and vertical datum. Independent gauge measurements are needed to assess agreement with the sea.

## Introduction

A ship crossing a harbour bar requires sufficient depth throughout its passage. The time and height of high water alone leave two questions open. When does the depth first become sufficient on the flood, and when does it cease to be sufficient on the ebb? A continuous curve of water level gives both times at its intersections with the required height. Its slope also indicates how rapidly the available depth is changing.

In a public lecture at Southampton, William Thomson (1882) described an hourly tide table as exceptionally generous in its coverage. His mechanical predictor already supplied intermediate heights throughout the day. A common drive maintained the astronomical frequencies, while the radius and initial angle of each crank represented the response of a particular harbour. A single line passing over the pulleys transmitted the sum of those motions to a pen.

Thomson, who became Baron Kelvin of Largs in 1892, appears as Sir William Thomson in the contemporary correspondence. The name *Kelvin machine* subsequently came to cover instruments with different gearing, capacities and methods of recording results (Woodworth, 2020). The historical starting point here is the British Association’s ten-component predictor, developed in 1872–1873 and preserved in the Science Museum in London.

How much of a harbour’s predicted tide can ten wheels reproduce? We compare the curve drawn by the installed gears with two astronomical predictions. One uses the same ten constituent names and the other uses the complete Cascais station series. Comparing them shows how much the choice of constituents matters and how a small difference in gear ratio accumulates over a year.

To turn the machine and watch the pen, open `tide_kelvin.html` in a browser. To inspect the full-size stand and individual components, open `tide_machine.html`. Both pages work offline. The section *Inspecting and operating the reconstruction* gives the controls and a handwheel reading to check.

## Origins of the British Association predictor

### From astronomical explanation to observations at a port

Newtonian gravitation explained why both the Moon and the Sun enter the problem of the tides. It left the harbour master with a formidable practical difficulty. The water observed at a quay has travelled through an ocean basin and across a continental shelf. It may have entered a narrow estuary and returned as a reflected wave. The astronomical configuration at a given moment is available to every observer, while the time of high water can differ by hours between ports on the same coast.

Crato (2022, pp. 137–139) traces the next step to Pierre-Simon Laplace, who brought the dynamics of ocean motion into tidal theory. One particularly fruitful idea was to separate the forcing into partial tides, each with a characteristic period. Schureman (1940, §1) also records Thomas Young’s argument for measuring the entire rise and fall. A record of intermediate levels preserves information about the shape of the tide that disappears when observations are reduced to a list of turning points.

British tide tables were already a substantial practical achievement before the arrival of mechanical prediction. Lubbock (1835) examined long series of observations at Liverpool. In the empirical tradition associated with his work, observations made under comparable astronomical circumstances could be grouped and used to find corrections to the expected time and height of the tide. Repeated observations supplied the local knowledge that a general theory of gravity could scarcely provide for a complicated harbour.

Woodworth (2020, p. 16) explains the geographical limits of this method. On much of the British coast, two broadly similar high waters occur in a lunar day. In parts of India and Australia the difference between successive high waters can be large. A rule that describes one high water well may perform poorly for the next. Moreover, a newly surveyed harbour seldom possessed anything like the accumulated records available for Liverpool or London.

Thomson (1882) made this difficulty visible to his audience. He displayed curves prepared by Captain Harris of the Admiralty from observations at Princess Royal Harbour in Western Australia and Broad Sound in Queensland. The records extended across 1877 and, in the latter case, into 1878. Some stretches seemed to show a conspicuous high water near noon on successive days. Looking across the fortnight revealed that the conspicuous tides clustered around new and full moon. Looking across a single day revealed how much the daytime and night-time heights could differ. A description based on the time of the most obvious high water had lost much of the evidence for the lunar motion.

### The computational cost of harmonic prediction

During the 1860s Thomson in Britain and William Ferrel in the United States worked independently on harmonic methods. Carlsson-Hyslop (2020) places these efforts within the practical problem of producing predictions for ports with very different tidal regimes. In 1867 the British Association for the Advancement of Science appointed a committee to improve the collection and harmonic analysis of observations. Thomson prepared the report published the following year, as Schureman (1940, §2) records.

The programme gave a gauge record a second use. After the times and heights had been read, the record could be examined for the part of its variation that kept time with each known astronomical period. For a particular port, the analyst wanted two quantities for every period. How large was that tide, and how far did its crest lag behind an agreed astronomical reference? Once established, these constants could be carried forward to a different year by calculating the appropriate starting angles.

Edward Roberts was one of the people who made that procedure practicable. Hughes (2007) traces his training from the Royal Greenwich Observatory, which he joined in 1860, to the Admiralty’s Nautical Almanac Office in 1864. Observing, reducing measurements and preparing numerical tables were familiar parts of that work. The Tidal Committee employed him as a calculator. In a retrospective account, Thomson (1882) described some eight years of work represented in the committee’s reports and the successive grants that sustained it.

The scale of the arithmetic can be illustrated without assuming a particular historical office routine. One ordinary year contains 8,760 hours. An hourly prediction with ten constituents requires 87,600 individual contributions to be evaluated and added. A finer time interval increases the work in proportion. The same calculation must be repeated for every port and every new year, even when the local constants remain unchanged. Extracting those constants from observations was a separate labour.

A machine could exploit a regularity in the work. Once a crank had been set to the proper radius and angle, every subsequent position followed from a uniform rotation. A train of gears could maintain the relative speeds for all ten constituents. The difficult part was to make a single pen respond simultaneously to every crank, preserving a small contribution even when much larger movements opposed one another.

### Curve-drawing machines and the summing line

There were precedents for generating a complicated curve by combining simple motions. At the Cambridge meeting of the British Association in 1845, Francis Bashforth had described a device for tracing curves and finding numerical roots of equations. When a dispute over the tide predictors later appeared in *Nature*, Bashforth (1881) drew attention to this earlier project and its possible application to tides. William Henry Leighton Russell (1869) had also presented a mechanical method of describing curves to the Royal Society. In his Southampton lecture, Thomson (1882) explicitly acknowledged both men.

Thomson gave a more personal account of the step that led to his own machine. On the way to the British Association meeting at Brighton in 1872, he discussed the problem with the engineer Beauchamp Tower. He showed Tower the arrangements he had tried. Tower recalled Charles Wheatstone’s alphabetic telegraph, in which a chain passed around a succession of pulleys. Thomson (1881a) remembered that the suggestion settled the outstanding question of how to combine the motions.

The flexible line allowed two moving pulleys to leave the pen stationary. When one pulley took up precisely the length released by the other, their contributions cancelled. The same geometry accommodated additional pulleys, each contributing a signed displacement.

The telegraph supplied a practical starting point. The tide predictor placed different demands on the flexible connection. Friction that might be quite tolerable in an intermittent signalling device could conceal a small gradual movement in a recorder. Thomson (1881a) considered a fine steel strip or wire for the purpose. At Brighton he obtained the Tidal Committee’s agreement to use part of its grant for the experiment. Before the meeting closed, he wrote to the Glasgow instrument maker White to order a model. Hardisty (2009, §1.7) also singles out Tower’s contribution to the solution.

Marsh (2024) supplies a detail of Thomson’s life at the time. He had bought the schooner *Lalla Rookh* in 1870. Questions of navigation occupied him both professionally and on the water.

### The Glasgow model, the London trials and the ten-wheel machine

Several different objects appear in accounts of 1872 and 1873. Their purposes explain much of the apparent disagreement about when the tide predictor was built.

- **The demonstration model.** The Science Museum Group catalogues a model dated 1872 as object 1881-12. Its materials include wood, lead, brass and cord. It measures only 370 × 470 × 120 mm. The catalogue describes its use in showing the British Association how the constituents could be combined and in obtaining support for a larger machine. The U.S. Coast and Geodetic Survey (1915, p. 10) describes an early feasibility model with eight components. The catalogue does not specify a count for the surviving demonstration model.
- **The two-component working model.** Roberts (1881) dated his own experiment to the spring of 1873. Hughes (2007) identifies A. Légé & Co. as collaborators in its construction. With two components a builder could already test the most revealing operation of a predictor, the gradual passage from reinforcement to cancellation as one motion overtook the other.
- **The British Association machine.** Hughes (2005, ch. 9) places construction of the ten-component machine in London in the summer of 1873 and records Roberts showing it to Thomson in October. It is the large instrument made by A. Légé & Co. and preserved as Science Museum Group object 1876-1129.

The London collection gives 1872 in the title of the large instrument. Schureman (1940, §353) and the U.S. Coast and Geodetic Survey (1915, p. 10) give 1873 for construction of the ten-component predictor. Woodworth (2020, Table 1a) uses 1872–1873. That interval covers the proposal at Brighton, the experimental work and the construction of the full machine. The museum’s two accession numbers identify separate objects.

The division of labour can be recovered in some detail from Thomson’s own account. Thomson (1881b) says that he engaged Roberts to calculate the tooth counts and supervise construction in London. He credits Légé’s firm with the arrangement of the wheelwork. These were consequential decisions. A maker working with whole numbers of teeth had to approximate astronomical ratios while allowing room for adjacent shafts, bearings and setting devices. An error in a starting angle produced a fixed phase offset. An error in the ratio accumulated every time the operator turned the handle.

### Evidence from the early tide curves

Thomson and Tait (1883, pp. 479–480) describe the effect of crank eccentricity on the recorded curve. With all pulley centres on their shaft axes, the pen traces a level line as the paper moves. Displacing a single centre produces a regular oscillation. The distance from the axis sets the amplitude, and the initial crank angle fixes the position of the crest on the paper.

With the principal lunar and solar semidiurnal cranks in motion, the solar crank gradually gains on the lunar one. The range contracts as the two contributions approach opposition and grows as they return to alignment. A steady drive thus produces the fortnightly variation in range. A diurnal contribution introduces a difference between successive crests.

Thomson (1882) pointed to a curve actually drawn by the first predictor on which the two high waters became nearly equal just as the two low waters became markedly unequal. This is a more demanding demonstration than the production of a single smooth wave. It shows why the analyst had to preserve phase as well as range and why observations of high water alone could miss an important part of a harbour’s behaviour.

The early instrument also embodied a deliberate compromise. Its little summing pulleys rode directly on crank pins. Each centre therefore moved sideways as well as up and down. Its vertical displacement was exactly sinusoidal, but the changing inclination of the line introduced an error into the addition. Thomson (1881b) explained that cost and simplicity had favoured this construction. The guided slides used in the subsequent Indian instrument addressed precisely this point.

### The disputed diurnal constituent

Two published lists differ over one of the daily constituents. The U.S. Coast and Geodetic Survey (1915, printed p. 10) gives **Q1**. Hardisty (2009, p. 21, following Eq. 1.11) gives **O1**. These symbols identify different periods. Over a long run the two hypothetical wheels would repeatedly move into and out of phase.

| Published account | Twice-daily group | Daily group | Shorter-period group |
|---|---|---|---|
| U.S. Coast and Geodetic Survey (1915) | M2, S2, N2, K2, L2 | Q1, K1, P1 | M4, MS4 |
| Hardisty (2009) | M2, S2, N2, K2, L2 | O1, K1, P1 | M4, MS4 |

Both lists allocate the ten positions in the same proportions. Five were assigned to the twice-daily group. Three daily positions, including the disputed one, allowed unequal successive tides. Two positions were given to faster motions capable of altering the shape of the flood and ebb. The selection reflects an interest in the form of the whole curve. A contemporary setting sheet or a measurement of the surviving train would help settle the remaining question. Both readings are carried through the numerical experiment below.

### South Kensington in 1876

The original predictor saw relatively little routine service according to the U.S. Coast and Geodetic Survey (1915, p. 10). Thomson (1882) recalled its description in the catalogue of the Loan Collection of Scientific Apparatus at South Kensington in 1876 and its subsequent place in the museum. By 1881 he was referring to it as British Association property on permanent deposit there. The ten-wheel instrument had already become an exhibition object while the practical business of predicting tides was expanding elsewhere.

The Science Museum Group gives about four hours for the machine to trace a year at a single harbour. That figure describes the passage of paper through a prepared instrument. Someone still had to obtain the constants, set the cranks, inspect the curve, read the turning points and prepare the entries for a printed book. The difference between making a curve and publishing a table shaped the next generation of machines.

## Development of mechanical tide prediction

### Observation, harmonic analysis and synthesis

Thomson’s instruments performed three successive operations. The gauge recorded the sea level, the harmonic analyser extracted the local constants, and the predictor used those constants to draw a curve for a future interval.

**Recording the past.** In his Southampton lecture, Thomson (1882) described a gauge like the one recording the Clyde at the entrance to Queen’s Dock, Glasgow. A float followed the water. Clockwork turned a paper cylinder once a day, while the float moved a pencil. Thomson showed the audience a week’s record. Each point on the resulting curve corresponded to a measurement at a particular time. Gaps, clock errors or a change in the reference height could affect every subsequent use of the sheet.

**Separating the motions.** William’s brother James Thomson had developed a mechanical integrator using a disc, a ball and a cylinder. William applied that device to harmonic analysis. In the arrangement he described, an operator turned a drive with the left hand and used the right to keep a steel pointer on the recorded curve. As the paper advanced, the integrators accumulated quantities from which the amplitudes and phases could be recovered. The operator’s ability to follow the trace had become part of the measurement.

The tidal analyser in Thomson’s account had eleven counters. Five pairs measured the two components needed to specify each of five oscillations. An additional integrator measured the area under the curve. The eleven readings therefore represented five pairs of coefficients and one overall integral. Thomson (1881a) described the machine to civil engineers. In the later lecture, Thomson (1882) explained the function of each counter. Woodworth (2020, §6) records how much of the later production analysis continued to be carried out arithmetically by staff.

**Composing the future tide.** At the predictor, the operator started with the recovered constants and the astronomical arguments for a new epoch. The gearing supplied time, the cranks supplied the individual oscillations, and the flexible line supplied their sum. The predictor needed no contact with the sea while it ran. The analysis could be repeated if better observations became available, while the same set of port constants could support many successive annual predictions.

### The India Office commission and the improved summation mechanism

The demand for predictions in the Indian Ocean gave the new method an unusually exacting practical test. William Parkes (1868) describes the evidence available when he was asked to predict the tides of Bombay and Karachi for 1867. He had borrowed three years of Bombay records, beginning in 1846, and plotted the first year as continuous curves. He questioned the adjustment of the automatic gauge. A fresh series at Karachi, recorded between March and August 1865, appeared more consistent.

Parkes could check his tables against a second set of observations. In Bombay, observers read a graduated staff every ten minutes from 28 January to 4 June 1867. In Karachi, a recording instrument supplied diagrams for the year. Hughes (2005) describes how comparison with observations led Parkes to revise his predictions for the second half of the year. This was the practical setting in which the greater flexibility of a harmonic predictor became valuable.

In May 1878 the Indian government commissioned a larger instrument from Roberts. Hughes (2005, ch. 9) places it in working condition by April 1879. A. Légé & Co. built the machine in London. It began with twenty constituents, twice the capacity of the British Association instrument. In 1891 one constituent was exchanged and four were added. The original twenty and the later twenty-four reported in catalogues thus describe different stages in the life of the same predictor, as the U.S. Coast and Geodetic Survey (1915, pp. 10–11) explains.

The Indian predictor also changed the way the individual motions were added. A small obliquity in a single length of line might appear harmless. A line passing over twenty moving pulleys had many opportunities to depart from the intended direction. In the improved arrangement the crank pin travelled across a slot while the carrier rose and fell in a straight guide. The pin could still describe its circle, but the centre of the pulley followed only the vertical part of that motion. Thomson (1881b) explicitly distinguished the slide in this instrument from his economical arrangement in the first machine.

The preparation of the constants extended well beyond the workshop. Thomson (1882) identified Roberts’s work in England and the work of Indian calculators under Major Andrew Baird, using forms developed in the British Association programme. Among the stations under analysis were Bombay, Madras, Port Blair and several sites on the River Hooghly. Each demanded its own observations and constants. In Southampton Thomson could show printed predictions of high and low water for fourteen Indian ports. The continuous traces from which the entries had been read contained far more information than the books could conveniently print.

### Attribution and the correspondence of 1879–1881

The dispute between Thomson and Roberts began before their public exchange in *Nature*. Roberts (1879) presented a preliminary account of the new machine to the Royal Society. Lindley (2004, p. 229) describes how even the title of that paper became an issue. George Gabriel Stokes, acting in an editorial capacity at the Royal Society, learned that Thomson wanted the title to identify the Indian instrument with his own design. The wording mattered because readers might understand *design* to mean either the general method of addition or the detailed design of a particular machine.

On 31 March 1881, Thomson (1881b) objected to a notice describing the India Office predictor as Roberts’s. He presented the second machine as a development of the first, credited Légé with the wheelwork and characterised Roberts’s duties as calculation and supervision. In doing so he supplied unusually specific evidence about the change from pulleys carried on cranks to straight-line slides.

Roberts (1881) replied on 14 April. He traced the Indian installation to his two-component model of 1873. He also said that the Indian authorities had invited him to undertake the design and had left him free to choose the makers. He referred readers to the official introductions to the Indian tide tables and described Thomson’s earlier involvement with his paper. On 21 April, Thomson (1881c) disputed Roberts’s account and pointed to the paper he had read to the Institution of Civil Engineers on 1 March and the discussion that followed it.

Bashforth’s letter of 19 May 1881 widened the question of priority again. A method of combining periodic motions had a history extending back before either of the machines in dispute. The sources permit several more precise attributions. Tower suggested the telegraph arrangement during Thomson’s work on tidal prediction. Thomson obtained institutional support and set out the method. Roberts calculated trains, supervised construction and undertook the Indian commission. Légé’s workshop determined how to arrange and make the wheelwork. The surviving letters disagree most sharply about how much of the second machine’s design followed from the first.

### The Southampton demonstration of 1882

On Friday 25 August 1882, Thomson delivered an evening lecture on the tides to the British Association. In the course of the same lecture he referred to the first machine at South Kensington, the second instrument operating in London for the Indian service and a third predictor physically before the audience. This sequence is essential when interpreting the remarkably precise engineering figures in his account.

For **British predictor No. 3**, Thomson (1882) described eleven pulleys then in motion and provision for fifteen constituents. He gave an example of a wheel with 802 teeth engaging another with 423. He explained that successive approximations by fractions had guided his choice of whole numbers of teeth. The U.S. Coast and Geodetic Survey (1915, p. 11) also describes the change from the earlier bevel gearing to spur wheels on short, stiff shafts. The new arrangement addressed the need for rigidity in a train with many simultaneous outputs.

A heavy flywheel smoothed the operator’s effort. Thomson reported that he could run through a year in about **twenty-five minutes**. That is the performance he associated with the machine on the lecture platform. The four-hour estimate in the London collection applies to the earlier ten-wheel instrument. The 802-to-423 pair likewise belongs to the later account. Using those figures for the first machine would conflate two different designs.

The third machine subsequently went to the French hydrographic service after an overhaul and the addition of another constituent. The U.S. Coast and Geodetic Survey (1915) describes the sequence, and Woodworth (2020, Table 1a) lists the instrument in its sixteen-component form. Its career illustrates how an instrument could continue in service under another name and with a different complement of wheels.

### The American solution to reading high and low water

A limitation of the drawn curve is most evident where its height changes least. Near a broad crest the observer can read the maximum height quite confidently while remaining uncertain about its time. Several minutes on either side may occupy almost the same level within the width of the ink line. The U.S. Coast and Geodetic Survey (1915, pp. 10–12) describes a way to sharpen the reading. With a second set of adjustments, a machine could draw the rate of change of height. A high water then appeared as a crossing of the zero line.

William Ferrel designed a predictor around the particular entries required for publication. Fauth & Co. of Washington completed it in 1882. The operator read numerical results directly for transcription to the printer’s form. The Survey used the instrument to prepare its tide tables from 1883 to 1910. Schureman (1940, §354) describes this American development alongside the British curve-drawing tradition.

The Survey’s second machine combined the two operations in a single run. Thirty-seven constituents contributed to the height calculation, while a second mechanism driven by the same handle followed the slope. An electrical contact and brake stopped the train at a predicted turn. The operator could then read time and height together. The Survey estimated ten to fifteen hours to set up, predict and tabulate a year for one station, depending on the complexity of the tide. This estimate includes transcription, a task outside the timing of a continuous British chart run.

## Mechanical prediction in hydrographic services

### Liverpool, Bidston and a second generation of machines

By the early twentieth century a large steamship approaching the Mersey represented a substantial investment waiting on the tide. The depth available over the approaches governed when it could enter, and the consequences of a poor estimate were felt in the organisation of the port. Carlsson-Hyslop (2020) follows the commercial, naval and academic interests that came together in the creation of the Liverpool Tidal Institute in 1919. Alfred and Charles Booth, of the Booth Shipping Line, supplied much of the original funding. The institute could undertake research on tides while providing a service that shipowners and harbour authorities were prepared to support.

Arthur Thomas Doodson extended both sides of the work. Doodson (1921) organised the many astronomical terms in the tide-generating potential into a systematic scheme. Doodson (1928) developed practical methods of sorting out nearby frequencies in observed records. Together these advances helped analysts decide what to measure in a gauge record and which of the possible constituents deserved a place on a machine with a limited number of shafts.

Woodworth (2020, §5) reconstructs the history of the machines used at Bidston. The Bidston Kelvin machine, made by Kelvin, Bottomley and Baird of Glasgow in the mid-1920s, began with 26 components and later carried 29. In 1929 Doodson acquired a second instrument from the Roberts family for £753 15s. Edward Roberts had designed it in 1906, and it had won a Grand Prix at the Franco-British Exhibition of 1908. With it came prediction work previously carried out by the family business, including work for the Hydrographic Office.

The Roberts–Légé instrument is an instructive example of the difference between capacity and actual installation. It had room for forty constituents, of which thirty-three were initially geared. The seven vacant positions allowed additional combinations to be fitted as their importance became apparent. The U.S. Coast and Geodetic Survey (1915, p. 12) describes the original provision. Woodworth (2020) records that Chadburns of Liverpool subsequently brought the machine to forty.

An internal assessment by Doodson, reported by Woodworth (2020, p. 22), compared the two machines with calculations made from the same constants. He put the discrepancies within about 0.05 ft, or 1.5 cm, in height and one minute in time. That is a test of the production of a specified mathematical tide. It holds the input constants fixed. A harbour observation also contains the effects of the weather, uncertainty in the constants and any tidal motions left out of the calculation. The distinction remains important when evaluating a digital reconstruction.

### The Portuguese predictor, 1924–1966

A separate Glasgow instrument entered Portuguese service at almost the same time as the Bidston Kelvin machine. The Instituto Hidrográfico (1998, p. 5), in an account incorporating an explanatory text by Carlos Lemos, identifies it as the fifth predictor of its type assembled by Kelvin, Bottomley and Baird. The firm completed it in 1924 and delivered it in 1925 to the Portuguese Navy’s Direcção de Hidrografia e Meteorologia Náutica. Woodworth (2020, Tables 1a and 2) identifies the Lisbon machine as a sixteen-component predictor. The number five denotes its place in the maker’s series.

For forty-one years the instrument contributed to the preparation of tables for mainland Portugal, Madeira, the Azores and ports in territories then under Portuguese administration. A change of port meant another collection of amplitudes and phase settings. A change of year meant working out the new astronomical starting conditions. The geographical reach of the service depended on the quality of the station records and on the staff who prepared those settings.

Crato (2022, pp. 137–141) recalls encountering the surviving predictor at the Instituto Hidrográfico in Lisbon and dates the change to automatic computation to 1966. He also describes a later mathematical application inspired by seeing the machine. His collaborators calculated the strength of variation at selected frequencies in large collections of time series. The same choice had made a finite set of wheels useful for the tide. Prior knowledge of the periods of interest can make it worthwhile to calculate those periods individually.

The distinction between the two machines matters for the numerical experiment below. It applies a Portuguese port’s constants to the ten positions available on the original British Association design. Reproducing the service instrument in Lisbon would allow six further terms.

### Wartime prediction for an unnamed coast

On 9 October 1943 Commander Farquharson sent Doodson a handwritten request for hourly water levels at a place identified as *Position Z*. The enclosed information consisted of eleven pairs of harmonic constants. The requested series covered four months beginning on 1 April 1944. Parker (2011, p. 40) describes Farquharson’s concern about the scarcity of local observations and the uncertainty of the inferred shallow-water terms. The precise route by which he obtained all eleven pairs remains uncertain.

Doodson had the Bidston Kelvin and Roberts–Légé machines at his disposal. Woodworth (2020, p. 22) identifies the two instruments in wartime service. The original ten-wheel predictor was already in the museum, and the large Doodson–Légé machine familiar from later photographs would arrive in 1950. Attributing the wartime calculation simply to *Kelvin’s machine* obscures this succession of instruments.

The Hydrographic Office adapted the predictions for individual landing beaches. The planning diagrams combined water levels with sunrise, sunset, moonrise, moonset and twilight. A landing craft needed water to approach, yet the beach obstacles had to be visible to the assault forces. Parker (2011) explains how the tides narrowed the suitable dates to 5, 6 and 7 June, while the weather influenced the final choice. The four months of hourly predictions had supplied a way to compare windows of opportunity under several simultaneous constraints.

### Production and checking of annual tide tables

The daily practice at Bidston is unusually well documented. Woodworth (2020, §§6–7) reproduces a photograph of the staff, examples of calculating aids and both sides of a setting card. The assistants who performed the arithmetic were called *computers*. At Liverpool most were women. Their work linked the gauge, the published astronomical arguments, the instrument and the printer.

**Reducing the observations.** Hourly heights were copied in rows, with the hours from 0 to 23 in successive columns. A cardboard stencil placed over the page exposed particular entries. Marks beside the openings supplied positive or negative weights. Doodson’s procedures made extensive use of small integers, so a sequence of additions, subtractions and doublings could replace repeated multiplication by long trigonometric decimals. Other stencils selected other patterns in the same data. The layout of the page mattered because shifting the stencil by one column changed the hours entering the calculation.

**Preparing a running card.** A constants card preserved the amplitudes and phase lags assigned to a port. A running card gave the actual settings for a specified date, in the order of the machine’s dials. One example reproduced by Woodworth (2020, Fig. 7) gives settings for Hilbre Island for both 1987 and 1988. The principal lunar amplitude changes slightly between the columns as the nodal correction changes. The principal solar amplitude stays the same. Those two columns show why an operator could return to the same port and still need to move the pins.

**Setting and checking.** On the later double-sided Doodson–Légé instrument, the front settings represented heights. The back settings included the speed of each constituent so that the second mechanism could compute the slope. The operator adjusted the amplitudes with fine screws, released a clutch to set a phase and tightened it again. A clutch left open could silently remove one constituent from the result. An experienced operator needed about an hour for the setup, after which a second computer checked the settings.

**Reading and editing.** Producing a year’s high and low waters could occupy an operator for one or two days. A junior computer then subtracted successive days’ times and heights. The resulting differences made an isolated transcription error easier to see than it would have been in a page of plausible entries. A senior computer reviewed the differences and plotted doubtful sequences when necessary. Questionable entries went back for examination. For major ports, special typewriters with continuous carbon tape produced sharp characters suitable for photographic reproduction.

Woodworth (2020, p. 27) gives about four days of elapsed time and thirty person-hours for a checked set of annual predictions for one port. The four-hour chart, the American estimate for a tabulated station and the Liverpool estimate for a checked set measure different amounts of human and mechanical work.

### The last mechanical predictors and the move to digital calculation

In 1947 Doodson asked Légé for an estimate for a predictor with at least thirty-five components. The eventual forty-two-component machine reached Bidston in December 1950 at a cost of £5,049. It began as a single-sided instrument and was converted to double-sided operation in 1956. The older Bidston Kelvin machine passed to the French hydrographic service. By the mid-1950s the Liverpool institute was supplying predictions under contract for as many as 180 ports a year, according to Woodworth (2020).

The change to electronic computers involved an economic judgement. A working predictor represented a large investment, trained staff knew how to check it, and its output brought in revenue. Woodworth (2020, p. 27, note 19) records Doodson’s concern about the cost to harbour authorities and the role of his successor Jack Rossiter in introducing digital computation. During the 1960s the balance shifted. Software could evaluate many more terms, change the interval between samples and repeat a run for a different station without physically resetting rows of cranks.

The National Oceanography Centre’s exhibition account records the conservation of the Roberts–Légé and Doodson–Légé machines by National Museums Liverpool in 2013–2015. Woodworth (2020) reports a particularly revealing test after restoration. The Doodson–Légé predictor produced high and low waters for Liverpool for 2016 close to those obtained with contemporary tidal software. Changing the means of calculation had left the underlying question intact. Given the same periodic motions, their amplitudes and their starting phases, what curve results when they are added together?

## Theory of harmonic prediction

### Astronomical frequencies and local response

The Moon pulls more strongly on the near side of Earth than on the far side. Relative to the acceleration of Earth’s centre, that difference produces a tide-generating force. The Sun contributes a second system of forces. As Earth rotates and the Moon moves along its orbit, the directions and strengths of these forces change. The leading lunar tide-generating potential has two maxima around Earth. A place passes through the pattern twice in a mean lunar day of about 24 hours 50 minutes. The principal lunar semidiurnal constituent, M2, therefore has a period of about 12 hours 25 minutes. The corresponding solar constituent, S2, has a period of 12 hours.

The regularity extends far beyond these two periods. Doodson (1921) organised the tide-generating potential into terms whose angular speeds are combinations of a few fundamental astronomical rates. Changes in the Moon’s distance and declination introduce neighbouring frequencies around the principal groups. A *constituent* is one periodic term in the forcing or in the observed response. Its subscript indicates the approximate number of cycles per day. K1 and O1 belong to the daily group. M2, S2 and N2 belong to the twice-daily group.

The response at a given frequency depends on how water moves through ocean basins, shelves, estuaries and channels. Depth affects propagation speed, reflection and resonance can amplify a particular frequency, and friction dissipates energy. These processes give the response its local amplitude and phase lag (Parker, 2007). Two harbours can therefore share the same M2 gear ratio while requiring different crank radii and initial angles.

### Recovering the constants from a tide gauge

Consider first a short interval during which the astronomical corrections can be held fixed. Let $t$ be elapsed hours, $\omega_i$ angular speed in radians per hour and $\theta_i=\omega_i t+V_i$ the astronomical angle of term $i$. One convenient form of the observation equation is

$$
h(t)=Z_0+\sum_{i=1}^{N}\big[a_i\cos\theta_i+b_i\sin\theta_i\big]+r(t).
$$

Here $Z_0$ is the mean level above the chosen datum. The residual $r$ includes unrepresented tidal motions, weather effects and measurement errors. With the frequencies given, the unknowns $Z_0$, $a_i$ and $b_i$ enter linearly. One can estimate them by choosing the values that minimise the sum of squared residuals over the observations. The trigonometric addition rule then gives

$$
a_i\cos\theta_i+b_i\sin\theta_i
=H_i\cos(\theta_i-g_i),\qquad
H_i=\sqrt{a_i^2+b_i^2},\qquad
g_i=\operatorname{atan2}(b_i,a_i).
$$

In this simple example the angles already refer to the chosen epoch and the amplitude factors are unity. Each fitted pair now has a mechanical interpretation. The amplitude $H_i$ determines how far the pin sits from the centre. The phase lag $g_i$ determines how far behind the astronomical angle the response reaches its maximum. The two-argument arctangent keeps the angle in the correct quadrant when the cosine coefficient is negative.

Doodson (1928) developed practical procedures for extracting constituents from long series of observations and examined how neighbouring terms disturb the estimates. Woodworth (2020, §6) describes the arithmetic filters used at Liverpool. The least-squares formulation above is a modern way to express the estimation problem. The historical staff could perform the separation using prepared sequences of sums and differences.

### Record length and frequency resolution

Two nearby frequencies can imitate a single oscillation over a short record. Suppose that their speeds in degrees per hour are $\sigma_1$ and $\sigma_2$. Their relative angle turns through 360° in

$$
T_{\mathrm{beat}}=\frac{360}{|\sigma_1-\sigma_2|}\ \mathrm{hours}.
$$

Parker (2007) discusses the Rayleigh criterion, which uses this interval as a first estimate of the record needed to distinguish the pair. The beat period of M2 and S2 is about 14.77 days. It rises to 27.55 days for M2 and N2 and 182.62 days for K1 and P1. A month of observations can reveal the spring–neap cycle while leaving the two close daily terms poorly determined. Record gaps, noise and the relative strengths of the components also affect the estimate.

### The spring–neap cycle

The M2 and S2 contributions are the vertical projections of two rotating vectors of lengths $A_M$ and $A_S$. For an angular separation $\Delta\theta$, their resultant has magnitude

$$
R(t)=\sqrt{A_M^2+A_S^2+2A_M A_S\cos\Delta\theta(t)}.
$$

When the pointers align, the amplitude reaches $A_M+A_S$. Half a beat later they oppose one another and the amplitude falls to $|A_M-A_S|$. At the M2 speed of 28.9841042° per hour, the solar pointer gains 1.0158958° each hour. It takes 354.37 hours to gain a full turn. This is the principal fortnightly modulation. The operator can turn the handwheel steadily throughout. The changing range comes entirely from the relative motion of the two cranks.

The envelope describes the two-term tide. Other constituents displace individual springs and neaps. As Schureman (1940) and Parker (2007) explain, daily terms also produce differences between successive high waters. At two crests roughly twelve hours apart, a daily contribution has turned nearly half a revolution. It can lift the first crest and depress the next.

### Shallow water and the shape of the curve

The sea also generates frequencies through interactions within the water itself. In shallow channels the speed of flow and the effective depth change over a tide. Quadratic terms in the dynamics mix oscillations. The identities

$$
\cos^2 x=\tfrac12(1+\cos 2x),\qquad
\cos x\cos y=\tfrac12[\cos(x+y)+\cos(x-y)]
$$

show how new frequencies arise. M2 interacting with itself produces a term at twice its speed, M4. Mixing M2 with S2 produces a sum at MS4 and a slower difference term. Schureman (1940, §§138–140) distinguishes *overtides* from *compound tides*. Their amplitudes and phases depend on the local flow.

A small overtide can steepen the flood and flatten the ebb, or do the reverse as its phase changes. The M4 and MS4 wheels in both published lists allow the pen to reproduce this asymmetry. Once the new frequencies have been identified and measured, an ordinary crank suffices for each. The predictor can reproduce part of the effect of nonlinear flow through linear addition.

### Annual astronomical corrections

The orientation of the Moon’s orbital plane varies over a cycle of about 18.6 years. This slow variation appears in the harmonic expansion as groups of closely spaced frequencies. Over a single year a group can often be represented by one wheel with small corrections to its radius and starting angle. Following Schureman (1940), Parker (2007) and Woodworth (2020), write $f_i$ for the nodal amplitude factor, $u_i$ for the phase correction and $V_i$ for the equilibrium argument at the time origin. For angles in radians the prediction becomes

$$
\eta(t)=Z_0+\sum_{i=1}^{N}f_i H_i\cos\!\left(\omega_i t+V_i+u_i-g_i\right).
$$

The running card therefore needs the effective amplitude $A_i=f_iH_i$ and the starting phase $\phi_i=V_i+u_i-g_i$. The lag enters with a minus sign. A positive lag delays a crest by $g_i/\omega_i$ hours relative to the corrected astronomical component. The datum enters once, as the position of the pen when the oscillating contributions sum to zero. This is why a machine adjusted for one harbour and one year could be set up for another using the same wheels.

### Mechanical synthesis of water level

The iron frame carries ten dials in two curved rows around a calendar. A handwheel and belt drive a vertical shaft whose gears distribute rotation to the horizontal shafts. A second, finer line passes alternately over and under the small pulleys. A weight maintains tension. The free end moves the pen across the travelling paper, so that one axis of the chart represents elapsed time and the other represents water level.

The directly mounted pulley described by Thomson and Tait (1883, pp. 479–480) traces a circle. In the guided arrangement illustrated by Woodworth (2020, Fig. 2), each pulley moves vertically. For a taut, inextensible line with vertical spans, raising an upper pulley by 1 mm lengthens each adjacent span by 1 mm. The free end supplies 2 mm of line. Raising a lower pulley by 1 mm releases the same amount. The two sides of each pulley explain the factor of two, and the alternating path determines the sign.

Let $z_i$ be the upward movement of each pulley from its middle position, $s_i=+1$ for an upper pulley and $s_i=-1$ for a lower one. With $P$ positive upwards at the pen, conservation of length gives

$$
P=2\sum_i s_i z_i,\qquad
z_i=s_i e_i\cos(\omega_i t+\phi_i),\qquad
e_i=\frac{S A_i}{2}.
$$

The crank eccentricity $e_i$ is measured in millimetres and $S$ is the scale in millimetres of pen movement per metre of water. Setting a lower crank half a turn away compensates for its reversed sign. Substitution gives $P=S(\eta-Z_0)$. The entire sum follows from the length of one line. The idealisation matters because an inclined run changes length by only the projection of a pulley’s motion along that run.

### High and low water as stationary points

With fixed settings the slope of the predicted curve is

$$
\frac{d\eta}{dt}=-\sum_i A_i\omega_i\sin(\omega_i t+\phi_i).
$$

At an ordinary high water this slope changes from positive to negative. At low water the change is reversed. Each term in the slope can be produced by advancing its crank by a quarter turn and scaling the amplitude by its angular speed. This is the mathematical reason for the second mechanism in the American predictor described by the U.S. Coast and Geodetic Survey (1915). It also explains why a small, fast constituent may influence the time of a turn more than its height suggests.

## Materials and methods

### Cascais station and reference series

The Portuguese browser calculator contains 81 stations. Twenty-two have a reference series, and 59 use time and height corrections to a reference port. The Cascais series contains 145 fitted constituents. The ten crank settings and shaft rates come from the Cascais demonstration in the FreeCAD model. The two predictions share a time origin and vertical datum.

The station lies at 38.69319° N, 9.41531° W. The run starts on **1 January 2027 at 00:00 Lisbon time**, coincident with 00:00 UTC. Mean level is set to **2.300 m above chart datum**, the Portuguese *zero hidrográfico* (ZH). The meridian correction is zero. The machine advances in elapsed hours throughout the year, including the days on which the civil clocks change.

The Instituto Hidrográfico (2012, pp. 3–3 and 3–5) lists M2 for Cascais as 0.988 m at 64.2° and S2 as 0.350 m at 90.6°. The browser station record gives 0.989191 m at 65.18924° and 0.344584 m at 91.04928°, respectively. The ratio of the two principal diurnal amplitudes to the two principal semidiurnal amplitudes is

$$
F=\frac{H_{K1}+H_{O1}}{H_{M2}+H_{S2}}
=\frac{0.069859+0.059824}{0.989191+0.344584}\simeq 0.09723.
$$

The semidiurnal tide dominates. The nominal M2 and S2 amplitudes alone give approximate neap and spring ranges of 1.289 and 2.668 m. The calculator’s 2020–2038 event statistics give mean neap and spring ranges of 1.266 and 2.813 m. Other constituents, astronomical corrections and the choice of events enter those averages.

### Constituent selection

Ranked by nominal amplitude, the first six terms in the Cascais station series are M2, S2, N2, K2, K1 and O1. The next four are SA, NU2, MU2 and 2N2. These ten names match the cranks in the Cascais demonstration. Four positions that Hardisty (2009) assigns to L2, P1, M4 and MS4 thus represent an annual and three additional semidiurnal components here. The published Q1 and O1 selections are evaluated separately below using the same Cascais station data.

Over a sufficiently long interval, distinct oscillations are approximately orthogonal. A cosine of amplitude $A$ then contributes about $A^2/2$ to the mean square. If the omitted terms have little mutual correlation, the mean square of their sum is approximately half the sum of their squared amplitudes. Keeping the largest terms should therefore remove much of the variance. In a finite year the cross terms need not cancel, $f_i$ changes the effective ranking, and a criterion based on the time of high water weights fast terms more heavily.

### Annual corrections and crank calibration

Each annual table in the reference calculation supplies an angle $E_{iy}=V_{iy}+u_{iy}$ and a factor $f_{iy}$ for constituent $i$ and year $y$. In this section $\sigma_i$ is in degrees per hour and $t_y$ is elapsed time from the start of year $y$ in UTC. The complex number

$$
C_{iy}(t)=H_i f_{iy}\exp\!\left[\mathrm{i}\frac{\pi}{180}
\left(\sigma_i t_y+E_{iy}-g_i\right)\right]
$$

represents a rotating pointer. Its real part is the height contribution. During the hour on each side of New Year, the reference calculation blends two annual predictions evaluated at the same instant. With $x$ the signed offset in hours from midnight, the weight of the later table is $W(x)=(8+15x-10x^3+3x^5)/16$ for $-1\leq x\leq1$. This gives equal weights at midnight.

The station calculation applies these annual tables to the fitted amplitudes and lags. The physical machine has two settings for each crank at the epoch, a radius $e_i$ in millimetres and an installed angle $\beta_i$ in degrees. Its effective amplitude is $2e_i/30$ metres. Its signed shaft rate $\Omega_i$ comes from the drive. The following table lets the reader compare the catalogue rate with the actual mechanical rate. The rows follow the cord from the fixed anchor to the pen.

| Crank | Station amplitude (m) | Greenwich lag (°) | Catalogue speed (°/h) | Signed shaft rate (°/h) | Radius (mm) | Installed angle (°) |
|---|---:|---:|---:|---:|---:|---:|
| K1 | 0.069859 | 54.31532 | 15.0410686 | -15.0410686 | 1.14520 | 219.24380 |
| SA | 0.041310 | 240.77185 | 0.0410686 | +0.0410686 | 0.62400 | 38.29047 |
| N2 | 0.211780 | 47.79115 | 28.4397295 | -28.4397630 | 3.08223 | 155.87869 |
| M2 | 0.989191 | 65.18924 | 28.9841042 | -28.9830508 | 14.39881 | 257.88252 |
| O1 | 0.059824 | 314.42007 | 13.9430356 | -13.9430356 | 1.03126 | 344.18718 |
| S2 | 0.344584 | 91.04928 | 30.0000000 | -30.0000000 | 5.16000 | 91.17000 |
| MU2 | 0.037738 | 22.58800 | 27.9682084 | -27.9657670 | 0.54915 | 229.26611 |
| K2 | 0.097657 | 88.63480 | 30.0821373 | -30.0812379 | 1.82557 | 238.02092 |
| 2N2 | 0.030734 | 28.55289 | 27.8953548 | -27.8934625 | 0.44864 | 232.09489 |
| NU2 | 0.039839 | 52.77255 | 28.5125831 | -28.5105087 | 0.57974 | 344.03493 |

For M2 the crank radius of 14.39881 mm gives an effective water amplitude of 0.959921 m. At midnight its contribution is −0.201503 m, almost cancelled by the N2 contribution of +0.187540 m. The sum of the ten contributions puts the nib 0.588289 mm above neutral, or **2.319610 m above ZH**.

### Inspecting and operating the reconstruction

| File in the Kelvin folder | What to do with it |
|---|---|
| `tide_machine.html` | Inspect the complete machine at its saved pose. Drag to orbit, Shift-drag to pan and scroll to zoom. In **Model inspector**, switch between solid and mesh, choose a camera view or make a section cut. Search for a component and use **Focus**, **Isolate** or **Hide**. **Show all** restores hidden parts. |
| `tide_kelvin.html` | Operate the animated tabletop mechanism alongside a station prediction. Select **Cascais**, choose **UTC**, and set **1 January 2027**. Under **Enlarge machine**, choose **Handwheel · one turn** and press **Play**. **Pen and paper** gives a close view of the recorder. |
| `tide_portugal.html` | Read the Portuguese station predictions, event times and reference levels in the offline calculator. Selecting another station in the Kelvin calculator changes its station curve. The mechanical pen continues to draw Cascais. |
| `kelvin_drive.FCStd` | Open the editable FreeCAD document. In **Operating settings**, select **Cascais demonstration**. On the **Handwheel** object’s **Data** tab, edit **Drive Degrees**. Read **Hours From Start** and **Height Above ZH** on **Frame, clock and tide height**. The document also contains the native Assembly motion study **Twelve-hour tide cycle**. |
| `kelvin_drive.ifc` | Open the static assembly in an IFC viewer to inspect components and their spatial relationships. |
| `kelvin_tide_machine.jpg` and `video.mp4` | Compare the photograph of the instrument with the film of the reconstruction. |

The full-size model stands approximately 1.82 m high, 1.00 m wide and 0.77 m deep. The stand and gearing can be examined on every side in `tide_machine.html`. Its Three.js scene contains all **671 FreeCAD solids**, represented by 1,693,286 display triangles, and 25 linework components. The **459 selectable components** include both single solids and compound parts. The animated tabletop in `tide_kelvin.html` displays 665 solids on a short base so that the registers and recorder fill more of the view.

For a cumulative forward handwheel rotation $D$ in degrees, elapsed time in hours is $t=3D/160$. The mechanical rotation about the positive $X$ axis is $-D$. One complete handwheel revolution thus advances the prediction by 6.75 hours. The cumulative angle distinguishes positions in which the handle has returned to the same orientation while the shafts have advanced by different amounts.

The input belt gives the input shaft six revolutions per handwheel revolution. The bevel pair multiplies this rate by three at the vertical shaft. With the handwheel turning forward, the shaft turns through −960° per predicted hour. Seven transverse branches distribute rotation through bevel and worm gearing. S2 turns at exactly −30°/h. The M2 drive gives −28.9830508°/h against the catalogue magnitude of 28.9841042°/h. The difference amounts to about 9.23° of M2 phase over 2027. The K1 and O1 registers use angular couplings to the vertical shaft. The calendar and SA register take their timing from S2.

### Frame mounting and clearance of the bevel wheels

The photograph and the Science Museum Group’s rotating views of object 1876-1129 show how the metal frame sits between the timber uprights. In the reconstruction, lateral trunnions support the upper casting. The full-height viewer makes it possible to isolate an upright or hide a frame member and inspect the shaft ends behind it. The bracket proportions and fastener dimensions are estimates fitted to the stand.

Seven transverse shafts end in mitre pairs along the vertical shaft. Four horizontal wheels lie below their transverse axes and three above. The two nearest the centre face away from one another. A narrow web separates their windows. The eighth horizontal wheel receives power from the large input bevel at the bottom. The casting has a stepped front face with rounded rectangular openings for these rims and a connecting vertical relief for the transverse wheels. Enlarged clearance at the bottom accommodates the input bevel.

The seven geared stations carry NU2, K2, S2, M2, N2, MU2 and 2N2 in descending order in the Cascais model. The photographs establish the visible shaft arrangement. They do not identify a unique mapping between these stations and the modern constituents. K1 and O1 have prescribed angular ratios to the vertical shaft, $\theta_i=(\sigma_i/960)\theta_{\mathrm{vertical}}$, where $\sigma_i$ is the positive astronomical rate in degrees per hour. Their cranks, pins and summing pulleys remain part of the mechanical calculation.

### Calendar and annual constituent

The Science Museum Group’s rotating photographic record of object 1876-1129 shows the scalloped rear casting, the horizontal shafts inside the frame and the large circular dial at the front. The exposed rear surface has no projecting cross-shaft, worm wheels or raised belt supports of the kind used in an external reduction train. A timber brace obscures part of the central hub. The photographs alone do not establish the internal transmission to the calendar.

The reconstruction therefore prescribes two further angular relationships. With $\theta_{S2}$ the signed solar semidiurnal angle, in degrees, the clockwise calendar indication and the annual harmonic crank obey

$$
\theta_{\mathrm{cal}}=-\frac{\theta_{S2}}{730},\qquad
\theta_{\mathrm{SA}}=-\frac{0.0410686}{30}\,\theta_{S2}.
$$

The calendar turns once in 8,760 hours, while the annual constituent completes one cycle in 8,765.821 hours. At the end of 2027 the calendar has advanced 360° and SA has advanced 359.760936°. The calendar supplies a time indication. Only SA contributes to the sum of water levels. These ideal constraints specify the two motions while leaving the mechanical transmission and its losses undetermined.

### Summing cord and recording cylinder

From the fixed anchor the cord visits K1, SA, N2, M2, O1, S2, MU2, K2, 2N2 and NU2, then descends to the pen. Each eccentric pin slides across a horizontal slot. Two vertical rails guide the carriage, so each pulley rises and falls while the adjacent spans remain vertical. The eleven straight spans and ten semicircular wraps have a combined pitch length of **4,962.360016 mm**.

Number the pulleys from $i=0$ at the fixed end and let $t$ be hours after the epoch. With angles expressed in degrees in the table above, the pen displacement $P$ in millimetres and the indicated water height are

$$
P(t)= 2\sum_{i=0}^{9}(-1)^{i+1}e_i
\cos\!\left[\frac{\pi}{180}(\beta_i+\Omega_i t)\right],
\qquad \eta_{\rm pen}(t)=2.300+\frac{P(t)}{30}\ \mathrm{m\ above\ ZH}.
$$

In model coordinates the nib elevation is $882+P$ mm. It writes on the chart sleeve at $X=210$ mm and $Y=-184.300$ mm. The sleeve has a radius of 85.300 mm about the vertical axis through $(210,-99)$ mm. Its rotation of −0.9375°/h advances the paper by about **1.396 mm per predicted hour**. One drum revolution takes 384 predicted hours.

The ink line follows the live nib. Its stored points are spaced 7.5 minutes apart in paper coordinates, with a window of 384 samples (48 hours). The ink is drawn 0.015 mm above the sleeve so that it remains visible. Hour marks and longer noon marks run along the lower margin. In FreeCAD, **Fresh Sheet** begins the trace at hour zero.

### Checking the pen and the station prediction

With the Cascais demonstration selected, the following readings can be reproduced by entering cumulative handwheel angles in FreeCAD. The same pen heights can be read from the animated mechanism at the corresponding elapsed times. The independent station column uses all 145 fitted constituents.

| Handwheel input | UTC on 1 January 2027 | Nib elevation (mm) | Pen (m ZH) | Station curve (m ZH) |
|---:|---|---:|---:|---:|
| 0° | 00:00 | 882.588289 | 2.319610 | 2.310609 |
| 360° | 06:45 | 889.908071 | 2.563602 | 2.517406 |

For the annual comparison, evaluate the browser’s Cascais curve and the saved crank settings every five minutes from 00:00 UTC on 1 January through 23:55 UTC on 31 December 2027. First compare the height obtained by tracing the cord with the alternating cosine sum above. Then compare each candidate prediction with the full station curve. For the constituent-selection experiment, keep the station amplitudes, Greenwich lags, astronomical rates and annual corrections for the indicated subset. For the mechanical prediction, use the installed radii, angles and shaft rates. In each case $d_k=\eta_{\rm test}(t_k)-\eta_{145}(t_k)$. The mean absolute and root-mean-square differences are

$$
\mathrm{MAE}=\frac{1}{n}\sum_{k=1}^n |d_k|,\qquad
\mathrm{RMS}=\sqrt{\frac{1}{n}\sum_{k=1}^n d_k^2},\qquad n=105{,}120.
$$

The browser calculator finds reference extrema from sign changes of the analytical slope, including the derivative of the annual blending weights. Each bracket is refined to one second. For the pen curve, bracket sign changes of its analytical slope on the five-minute grid and refine by bisection. Pair turns of the same type in chronological order within three hours. A positive timing difference means that the pen reaches the turn later. Evaluate each height at the extremum of its own curve.

## Results

### Agreement of the cord and crank calculations

Using the full stored precision of the settings, the browser’s cord-derived height agreed with the independently evaluated ten-crank sum at all 105,120 sampled instants within $2\times10^{-12}$ m. The sum of the eleven span lengths and ten wrap lengths stayed within $10^{-9}$ mm of the specified cord length. These are numerical checks of the guided mechanism. They establish internal consistency at the sampled positions. The sampled pen heights ranged from **0.543692 to 4.097326 m ZH**.

### Water levels over the 2027 prediction year

| Prediction | Height at the epoch (m ZH) | RMS difference (mm water) | Largest absolute difference on the grid (mm water) |
|---|---:|---:|---:|
| All 145 Cascais station constituents | 2.310609 | 0 | 0 |
| Ten astronomical constituents from the 1915 account, with Q1 | 2.282659 | 73.81 | 238.78 |
| Ten astronomical constituents from Hardisty (2009), with O1 | 2.234573 | 57.93 | 212.08 |
| Ten Cascais crank names evaluated with the station constants and astronomical rates | 2.317685 | 37.38 | 145.91 |
| **Guided machine with the installed Cascais settings and gear ratios** | **2.319610** | **76.89** | **247.52** |

For the installed machine the mean absolute difference was **62.16 mm** and the mean signed difference was **+0.04 mm**. The largest sampled difference occurred at 20:45 UTC on 31 December, when the pen read 247.52 mm higher than the station prediction. At the recorder scale this is **7.43 mm of pen travel**.

### Timing and height of high and low waters

All 1,411 reference extrema in 2027 had a unique counterpart of the same type within the matching window. The height differences in the last column compare each curve at its own turning time.

| Event | Count | Mean signed time (min) | Mean absolute time (min) | RMS time (min) | Largest absolute time (min) | RMS height (mm water) |
|---|---:|---:|---:|---:|---:|---:|
| High waters | 705 | +8.91 | 9.36 | 11.87 | 42.22 | 44.02 |
| Low waters | 706 | +12.88 | 12.95 | 14.94 | 45.08 | 45.08 |
| All turns | 1,411 | +10.90 | 11.16 | 13.49 | 45.08 | 44.55 |

The largest timing difference occurred at low water on 6 December. The station curve reached **1.745593 m ZH at 14:24:17 UTC**. The pen reached **1.727366 m ZH at 15:09:22 UTC**, about 45 minutes later and 18.23 mm lower.

## Discussion

### Constituent selection and gear ratios

For Cascais in 2027, replacing Q1 with O1 in the historical ten-name selection reduced the RMS difference from 73.81 to 57.93 mm. This comparison concerns the response at Cascais. The identity of the constituent fitted to the nineteenth-century instrument remains a historical question.

At the astronomical rates, the ten Cascais names gave an RMS difference of 37.38 mm. The installed mechanism gave 76.89 mm against the same reference. The latter comparison includes the fixed crank settings, the signed mechanical ratios and the omitted constituents. These effects interact through phase. Subtracting the two RMS values would not isolate an error due to gearing alone.

### Sensitivity of the time of a tidal turn

The low water on 6 December illustrates how a small change in slope can shift the time of an extremum. Let $t_c$ denote the time of a reference turn and $\epsilon=\eta_{10}-\eta_{145}$ the difference between the two curves. Expanding the ten-term slope about $t_c$ gives the first-order timing shift for nonzero reference curvature.

$$
\delta t\simeq-\frac{\epsilon'(t_c)}{\eta_{145}''(t_c)}.
$$

Near a broad high or low water, the magnitude of $\eta_{145}''(t_c)$ is small. A constituent with little influence on height can then appreciably alter the time of the turn. This sensitivity helps explain the importance of the separate derivative mechanism in the American predictor.

### Mechanical precision and limits of the model

A 0.010 mm error in crank radius changes the represented water amplitude by $2(0.010)/30$ m, or 0.667 mm. A one-degree M2 phase error can change the instantaneous height by about 16.75 mm. A persistent speed error of ten parts per million would accumulate about 2.54° of M2 phase error over 2027, enough to shift the indicated level by about 43 mm near the steepest part of that component. A useful test of a working machine would therefore track the relative angle of the handwheel and M2 dial during a long forward run.

The kinematic calculation assumes rigid shafts, a taut cord and a constant paper radius. The sampled agreement between cord length and pen travel tests those assumptions as implemented. A working instrument also has bearing friction, belt slip, play at the tooth flanks, paper creep and wear. Measuring phase drift and starting torque on a physical build would test effects beyond the kinematic comparison.

Encarnação (2026, §7) examines the related problem of available traction in Kelvin’s disc–globe–cylinder integrators. Their rolling contacts differ from the bevel gears, worms and pulleys of the tide predictor. A force estimate for this instrument would require its own contact and friction measurements.

## Conclusions

Lord Kelvin’s tide predictor replaced thousands of repeated additions with the continuous movement of a single line. Its design made the separation of astronomical rates from local response tangible. The wheels could retain their relative speeds while a change of port required a fresh set of amplitudes and phases. The work of observing the sea, estimating the constants and checking the output remained central to the production of a tide table.

The guided mechanism makes the harmonic sum directly observable. At midnight on 1 January 2027 its ten cranks put the pen at 2.319610 m ZH. One turn of the handwheel advances the time by 6 hours 45 minutes and moves the pen to 2.563602 m ZH. Both readings can be reproduced in FreeCAD and in the tabletop viewer.

Across the year the fixed mechanical settings differed from the full Cascais station prediction by 76.89 mm RMS in height and 11.16 minutes in mean absolute turning time. Those measures answer different questions about the height curve. Agreement with observed sea level would require independent measurements at the gauge on the same datum and time scale.

## References

- Bashforth, F. (1881). [Tide-Predicting Machines](https://doi.org/10.1038/024053b0). *Nature*, **24**, 53. Letter of 19 May.
- Carlsson-Hyslop, A. (2020). [How the Liverpool Tidal Institute was established: industry, navy and academia](https://doi.org/10.5194/hgss-11-139-2020). *History of Geo- and Space Sciences*, **11**, 139–156.
- Crato, N. (2022). [O Preditor de Kelvin](https://icom-portugal.org/wp-content/uploads/2022/07/boletim_ICOM_portugal_18_jul_2022.pdf#page=137). *Boletim ICOM Portugal*, série III, **18**, 137–141.
- Doodson, A. T. (1921). [The harmonic development of the tide-generating potential](https://doi.org/10.1098/rspa.1921.0088). *Proceedings of the Royal Society of London A*, **100**, 305–329.
- Doodson, A. T. (1928). [The analysis of tidal observations](https://doi.org/10.1098/rsta.1928.0006). *Philosophical Transactions of the Royal Society of London A*, **227**, 223–279.
- Encarnação, R. (2026). *Kelvin’s Machine for Differential Equations, Run. Two Disc-Globe-Cylinder Integrators of 1876, Each Driving the Other, Modelled with the Ball’s Weight as Its Only Grip*. Bit and Being, November. Preprint.
- Hardisty, J. (2009). [History of tidal and turbine science](https://catalogimages.wiley.com/images/db/pdf/9780470724514.excerpt.pdf#page=19). In [*The Analysis of Tidal Stream Power*](https://doi.org/10.1002/9780470743119), ch. 1, §1.7, pp. 20–22. John Wiley & Sons.
- Hughes, P. (2005). [*A Study in the Development of Primitive and Modern Tide Tables*](https://doi.org/10.24377/LJMU.t.00005645). Doctoral thesis, Liverpool John Moores University. See especially ch. 9, §9.7.
- Hughes, P. (2007). [Roberts, Edward (1845–1933), tidal computer](https://doi.org/10.1093/ref:odnb/94050). *Oxford Dictionary of National Biography*. Oxford University Press.
- Instituto Hidrográfico (1998). [Previsor de marés de Lord Kelvin](https://www.hidrografico.pt/documents/470/19980201_Hidromar_24.pdf#page=5). *Hidromar*, **24**, 5. Includes the instrument description by Carlos Lemos.
- Instituto Hidrográfico (2012). *Tabela de Marés 2013. Volume I, Portugal*. Marinha, Lisbon. See pp. 3–3 and 3–5.
- Lindley, D. (2004). [*Degrees Kelvin: A Tale of Genius, Invention, and Tragedy*](https://doi.org/10.17226/10736). Joseph Henry Press, Washington, DC. See ch. 5, p. 229.
- Lubbock, J. W. (1835). [Discussion of tide observations made at Liverpool](https://doi.org/10.1098/rstl.1835.0017). *Philosophical Transactions of the Royal Society of London*, **125**, 275–299.
- Marsh, A. (2024). [Past Forward: Brass for Brains](https://doi.org/10.1109/MSPEC.2024.10551791). *IEEE Spectrum*, **61**(6), 68.
- National Oceanography Centre (undated). [The exhibition – Roberts-Légé and Doodson-Légé machines](https://livnocweb2.nerc-liv.ac.uk/tide-and-time/exhibition). *Tide and Time*, Liverpool.
- NOAA (2006). [37 tidal constituents](https://tidesandcurrents.noaa.gov/ofs/publications/CS_Techrpt_024_SkillAss_WLsCUs_2006.pdf#page=63). Technical Report NOS CS 24, Appendix C.
- Parker, B. B. (2007). [*Tidal Analysis and Prediction*](https://repository.library.noaa.gov/view/noaa/50576). NOAA Special Publication NOS CO-OPS 3. Center for Operational Oceanographic Products and Services.
- Parker, B. (2011). [The tide predictions for D-Day](https://doi.org/10.1063/PT.3.1257). *Physics Today*, **64**(9), 35–40.
- Parkes, W. (1868). [On the tides of Bombay and Kurrachee](https://www.jstor.org/stable/108933). *Philosophical Transactions of the Royal Society of London*, **158**, 685–696.
- Roberts, E. (1879). [Preliminary note on a new tide-predicter](https://www.jstor.org/stable/113758). *Proceedings of the Royal Society of London*, **29**, 198–201.
- Roberts, E. (1881). [The Tide Predicter](https://doi.org/10.1038/023555b0). *Nature*, **23**, 555.
- Russell, W. H. L. (1869). [On the mechanical description of curves](https://makingscience.royalsociety.org/items/ap_51_12/unpublished-paper-on-the-mechanical-description-of-curves-by-w-h-l-william-henry-leighton-russell). Paper read on 17 June, Royal Society Archives, London, AP/51/12. [Published abstract](https://doi.org/10.1098/rspl.1869.0022) in *Proceedings of the Royal Society of London*, **18**, 72–73.
- Schureman, P. (1940). [*Manual of Harmonic Analysis and Prediction of Tides*](https://tidesandcurrents.noaa.gov/publications/SpecialPubNo98.pdf). U.S. Coast and Geodetic Survey, Special Publication 98. Revised edition, reprinted with corrections in 1958.
- Science Museum Group (undated). [*Model to Demonstrate Combination of Tidal Constituents, 1872*](https://collection.sciencemuseumgroup.org.uk/objects/co53906/model-to-demonstrate-combination-of-tidal-constituents-1872-demonstration-model). Science Museum, London. Collection object 1881-12.
- Science Museum Group (undated). [Rotating photographic record of the ten-component predictor](https://collection.sciencemuseumgroup.org.uk/embed/rotational/smgco-360/f7695f9a-bb35-4fe7-900e-fea4a523e21f). Science Museum, London, object 1876-1129.
- Science Museum Group (undated). [*William Thomson’s Tide Predicting Machine, 1872*](https://collection.sciencemuseumgroup.org.uk/objects/co53901/william-thomsons-tide-predicting-machine-1872). Science Museum, London. Collection object 1876-1129, made by A. Légé & Co.
- Thomson, W. (1881a). [The tide gauge, tidal harmonic analyser, and tide predictor](https://doi.org/10.1680/imotp.1881.22262). *Minutes of the Proceedings of the Institution of Civil Engineers*, **65**, 2–25.
- Thomson, W. (1881b). [The Tide Predicter](https://doi.org/10.1038/023482a0). *Nature*, **23**, 482.
- Thomson, W. (1881c). [The Tide-Predicter](https://doi.org/10.1038/023578a0). *Nature*, **23**, 578.
- Thomson, W. (1882). [The tides](https://sourcebooks.fordham.edu/mod/1882kelvin-tides.asp). Evening lecture to the British Association for the Advancement of Science, Southampton, 25 August. See also the [illustrated transcription](https://zapatopi.net/kelvin/papers/the_tides.html) for the instruments and diagrams.
- Thomson, W., and Tait, P. G. (1883). [Continuous calculating machines](https://doi.org/10.1017/CBO9780511703928.006). In *Treatise on Natural Philosophy*. Cambridge University Press. See pp. 479–480.
- U.S. Coast and Geodetic Survey (1915). [*Description of the U.S. Coast and Geodetic Survey Tide-Predicting Machine No. 2*](https://books.google.com/books/about/Description_of_the_U_S_Coast_and_Geodeti.html?id=ydM3AAAAMAAJ). Special Publication 32, Serial 16. Government Printing Office, Washington, DC. See pp. 5–10.
- Woodworth, P. L. (2020). [Tide prediction machines at the Liverpool Tidal Institute](https://doi.org/10.5194/hgss-11-15-2020). *History of Geo- and Space Sciences*, **11**, 15–29.
