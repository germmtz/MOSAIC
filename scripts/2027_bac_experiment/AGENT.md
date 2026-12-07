# Project context
This work is conducted within the context of the "MOSAIC" project. In this project, we want to find a way to optimize the spatial arrangement of varieties in varietal mixtures. We have conducted a first experiment in pots with 10 durum wheat genotypes grown in all possible pairwise combinations. This has allowed us to estimated base-line yields and interactions coefficients between all varieties using a DGE, IGE, and DGExIGE quantitative genetics model (see folder C:\Users\montazeaud\Documents\RECHERCHE\2024_MOSAIC\MOSAIC_analyses)

My colleague has used this data to explore possible spatial arrangements (see everything done in folder C:\Users\montazeaud\Documents\RECHERCHE\2024_MOSAIC\MOSAIC_solver). He has worked with elementary small motifs (e.g., 2x2, 3x4, etc) that are supposed to be relpicated next to each other (tilling approach). Plant yield is computed based on a 4-neighbour approach using the formula explained in C:\Users\montazeaud\Documents\RECHERCHE\2024_MOSAIC\MOSAIC_analyses\ReadMe.md.

What I want to do here is to conduct power analyses to see if I will be able to detect grain yield differences between different plant arrangements using predictions from my colleagues

# fixed parameters
To conduct this experiment, I will have access to 94 growing trays. In each tray, there are 20 rows x 16 columns. I want to grow plants with three modalities : best possible spatial distribution, random distribution, worst possible spatial distribution. Use elementary motifs with equal variety frequencies. Repeat each selected motif literally from the top-left corner of the 20 x 16 tray and crop any partial tiles at the edges. Keep the cropped pattern exactly as tiled, even if the full tray deviates from 50:50.

# simulation instructions
I want you to populate plants within each tray starting from the top left corner and replicating the elementary motifs until the tray is full. Then, I want you to compute the expected yield of each individual plants based on its genotype and the genotype of its 4 neighbours. Here, I do want you to account for borders, i.e., plants in the borders have a reduced number of neighbours, we do not assume an infinite or toric design, i.E., we want plants on the border to experience less competition. Once you have the expected phenotypic value of each individual plant within each tray, I want you to add some noise to this individual phenotype, first a tray effect, then a row and colomn effect, and finaly a redisual random measurement error for each plant. You will find reference variance values in C:\Users\montazeaud\Documents\RECHERCHE\2024_MOSAIC\MOSAIC_analyses\data\2027_bac_experiments\rapport_effet_bacs.pdf, especially in Table 3 where (tray = "Bac")

# power analyses
We will first only explore configuration with 2 varieties in equiproportion. I want you to conduct power analysis for all elementary motifs found in C:\Users\montazeaud\Documents\RECHERCHE\2024_MOSAIC\MOSAIC_solver\RESULTS\2varieties_upto4x6\2v_equi_upto4x6.tsv. For each motif, I want you to identify the best varietal composition and spatial configuration (as done in C:\Users\montazeaud\Documents\RECHERCHE\2024_MOSAIC\MOSAIC_solver\RESULTS\2varieties_upto4x6\2v_equi_upto4x6.html). Use the selected best and worst layouts for all replicates in their respective treatments. Use 2 to 15 trays per treatment (45 trays at the largest allocation). Generate the layout for each random-treatment tray as described below. FOr each replicates, I want you to affect randomly drown tray, row within tray, column with tray, and residual errors (using Table 3 of C:\Users\montazeaud\Documents\RECHERCHE\2024_MOSAIC\MOSAIC_analyses\data\2027_bac_experiments\rapport_effet_bacs.pdf) to the yield of each individual plants. Finally, I want you to perform a statistical analysis comparing the total grain yield of the 252 interior plants per tray (rows 2 through 19 and columns 2 through 15). Exclude the first and last row and column from harvested yield, while retaining border plants as neighbours when predicting yields on the full planted tray. Fit a linear model to one total grain yield per tray, with spatial arrangement (best, worst, random) as the fixed effect. Between-tray variability enters the fitted model through the residual. Retain the simulated tray, row-within-tray, column-within-tray, and plant residual effects when generating yields. As an output of this analysis, I want to see -log10(p-value) of the best vs worst (or best vs random) as a function of replicate number, with two side by side panels (best vs worst panel a, best vs random panel b). Please

## Random treatment

For each motif size, use the same two genotypes and the exact plant count of each genotype in the final best tray after tiling and cropping. Independently shuffle those plants across all 320 positions of each random-treatment tray. Draw a fresh layout for every random tray in every simulated experiment. For example, if the best tray has 176 plants of genotype 117 and 144 of genotype 35, each random tray uses those same counts in an independently shuffled layout.

This design matches the best and random full-tray planting composition. Their harvested interior compositions can differ after excluding the borders. Sampling multiple layouts lets the comparison account for variation among random layouts. The general design principle is discussed by Judd, Westfall, and Kenny (2012), [Treating stimuli as a random factor in social psychology](https://doi.org/10.1037/a0028347).

# Output format
Organize both power analysis reports with one main section per unique best tiling pattern. Group motif sizes whose best patterns match up to quarter-turn rotations, even when their worst patterns differ. Start each best-pattern section with its matching motif dimensions and give each motif size its own subsection, worst layout, and simulation results. Keep the highest best yield as the selection criterion in power_analysis.Rmd. Include full best, worst, and example random trays, a tray-total linear model results table, and side-by-side -log10(p-value) plots for both contrasts.

Name each motif-size subsection with the elementary motif dimensions, in rows x columns. Outline the first copy of that motif in the top-left corner of the best and worst trays. The random tray is shuffled across the full tray.

Assign a distinct color to each genotype and use that color consistently across all sections and arrangements. Label the genotype colors in each tray figure.

For each motif-size comparison, report genotype counts and percentages only for the 252 harvested interior plants and flag deviations from 50:50. Report the composition of the example random tray and the probability that a random tray deviates from 50:50 after excluding the border. Fade the excluded plants in the full tray illustrations.

Run 1,000 simulated experiments per motif size with 2 to 15 trays per arrangement. For each motif-size comparison, report the mean yield difference in grams per tray and the estimated power at 15 trays per arrangement for both contrasts. Define estimated power as the percentage of simulated experiments in which the named contrast has a two-sided p-value below 0.05. Render the R Markdown report to HTML for viewing.

End the report with a count of the unique fixed best and worst tiled patterns, together and by treatment, and list the motif sizes in each group. Reduce each motif to its smallest rectangular repeat and count quarter-turn rotations as one layout, preserving genotype identities. Do not equate layouts solely by reflection or translation. Count the repeating patterns before tray cropping and retain every motif size and orientation in the power analysis. Exclude randomly shuffled trays from this count.

# Interaction with human
Please ask any time something is unclear, rather than taking your own decisions
Once you are ready to launch the simulation, please let me know in the chat what you will do exactly, so I can check that you have understood

# checks
make sure the yield you compute (sum of grain per tray) are correct. To do that, you can compare with yield computations done in the RESULTS folder from MOSAIC_solver.

# file organisation
Please run the power analysis in R. Save the power analysis scripts in C:\Users\montazeaud\Documents\RECHERCHE\2024_MOSAIC\MOSAIC_analyses\scripts\2027_bac_experiment. Avoid creating unecessary temporary files. Please save the output .Rmd in C:\Users\montazeaud\Documents\RECHERCHE\2024_MOSAIC\MOSAIC_analyses\outputs\2027_bac_experiment

# important remark
I do not want you to simulate all possible spatial arrangements for each motif size: only the one with the best yields, and their corresponding worst
