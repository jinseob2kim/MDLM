[Date]

The Editor
*Statistics in Medicine*

Dear Editor,

I am submitting the manuscript "How a Straight Line Draws a U: The multidimensional linear model and inference for the nadir" for consideration as a Research Article in *Statistics in Medicine*.

The exposure at the bottom of a U-shaped association, the nadir, is often what clinicians want to know: the blood pressure, serum sodium or body mass index associated with the lowest risk. It is usually read off a quadratic regression or a spline. The manuscript shows that where such a fit puts the nadir depends on the shape it assumes for the arms of the curve, and that, for a normal exposure, the resulting error has a predictable direction.

The main contributions are as follows.

1. **Which way the nadir moves (Theorem 2).** For a normal exposure whose mean lies off the nadir and a fixed exponent between 1 and 2, a working model with arms that are too steep puts the fitted nadir beyond the true one, away from the data, and one with arms that are too flat pulls it towards the data, but never past the mean of the exposure. When the design and the true curve are both symmetric about the nadir, any symmetric model with a unique best fit recovers it whatever its arms (Theorem 1), and a uniform design of equal mean and variance can reverse the direction (Appendix B), so the direction depends on the whole shape of the design.

2. **A mechanism for spurious subgroup differences.** Shah, Thabane and Gerstein (2022) observed that spline nadirs move towards each subgroup's mean and asked whether U-shaped relationships are artefactual. Theorem 2 gives one mechanism: when two subgroups share a nadir but their exposures lie on opposite sides of it, wrong arms move the fitted nadirs apart, and the difference does not vanish as the sample size grows. In our simulations with equal true nadirs and a total sample size of 4000, quadratic regression rejected the null hypothesis of equal nadirs in 55% of replicates with straight arms, and restricted cubic splines with four knots fitted in each subgroup rejected it in 70% to 100% of replicates across five scenarios, whereas the model with an estimated exponent held the nominal level (3.7% to 5.5%) in the four whose curves belong to the family. In the fifth, where both subgroups had the same asymmetric curve, estimating the exponent did not prevent a spurious difference (26% rejection), but the cubic score test flagged the misfit in 98% of these replicates. The level is not held at the cost of power: when the true nadirs differed by 0.5, the model with an estimated exponent detected the difference in 96% to 98% of replicates at a total sample size of 1000, against 51% for a generalized additive model, which rejected a true null in at most 1.2% of replicates. A spline with six knots in each subgroup removed most of the spurious differences, but its estimates of the difference were 1.1 to 2.4 times as variable as those with an exponent estimated in each subgroup, and it shrank the true difference of 0.5 to 0.45.

3. **A model whose parameters are the nadir and the floor.** In the multidimensional linear model (MDLM), a vector moves along a straight line as the exposure increases and the outcome records its length, so the mean is a hyperbola whose parameters are the nadir, the floor and the slope of the arms. Covariates are further directions: the component along the motion shifts the nadir and the perpendicular component sets the floor. The model is a power-link generalized linear model with a quadratic predictor; for a nonnegative outcome and exponents between 1 and 2 its least-squares criterion is convex. An observation exponent $\lambda$ places quadratic regression ($\lambda = 1$) and the hyperbola ($\lambda = 2$) in one family. Estimating $\lambda$ restores consistency when the true curve belongs to the family, under conditions on the design and the search range; five distinct exposure values already identify a U with a positive floor (Supplementary Proposition S1). The manuscript gives delta-method intervals based on a joint sandwich estimate, and Fieller sets for a fixed exponent.

The applications, length of hospital stay in SUPPORT with six physiological exposures and the age–wage profile in the Survey of Labour and Income Dynamics, show a U and an inverted U. Neither dataset favoured $\lambda = 2$, and the manuscript says so in the Introduction: the geometry does not need the hyperbola, since the nadir, its shift by covariates and the angles between directions are functions of the quadratic form for every $\lambda$, and the floor and its lift are read from it through $\lambda$.

I think the work suits *Statistics in Medicine* because nadirs are routinely reported in clinical and epidemiological research and often compared across subgroups, and the results translate into simple advice: check whether the design is symmetric about the nadir, estimate the shape of the arms, and estimate it in each subgroup and check each fit with the score test before comparing nadirs. The theory and simulations concern continuous outcomes, but the symmetry result (part (a) of Theorem 1) carries over to a binomial likelihood, which covers binary outcomes such as mortality, and to a Poisson likelihood without an offset.

The model was first described informally in two blog posts in Korean by the author (2018 and 2019), which are cited in the manuscript. This manuscript is its first full development; it has not been published and is not under consideration elsewhere. Code reproducing every number, table and figure is publicly available at <https://github.com/jinseob2kim/MDLM>. The use of AI assistants is disclosed in the manuscript.

The author declares no conflict of interest.

Sincerely,

Jinseob Kim
Zarathu Co., Ltd., Seoul, Republic of Korea
jinseob2kim@zarathu.com
