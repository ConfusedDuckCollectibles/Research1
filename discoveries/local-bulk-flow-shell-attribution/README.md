# A finite-shell check on the source of local galaxy motion

**Finding:** An exterior shell that contributes less than half the measured motion does not, by itself, establish that most of the motion comes from inside the sphere. Matter beyond the shell can provide the difference. The center-force identity used to motivate that inference also does not generally give the average force across the sphere. These are checks of the interpretation, not a revised measurement of the motion.

## The statement being checked

Duangchan, Valade and Libeskind, [*Quantifying the local bulk flow anomaly with ΛCDM predictions*, v1](https://arxiv.org/html/2612.07462v1), define bulk flow as mean velocity in a sphere (Eq. 1) and calculate the mean gravitational acceleration due to an exterior shell (Eqs. 8–11). Figure 4 compares the **magnitude** of that shell contribution with the **magnitude** of the total bulk flow. Section 5.1 uses the central-force difference to discuss a ratio that saturates below one, then connects the small finite-shell ratio to strong interior sourcing. Section 6 notes that the gravitational analysis itself was restricted to exterior shells.

The shell calculation in Eqs. 8–10 can be correct even though the interpretation does not follow. Nothing here recomputes Figure 4, tests the reported bulk-flow tension against ΛCDM, or rules out the proposed influence of nearby structures.

## 1. A center-force subtraction is not a full sphere average

Let the test sphere have radius $R$, and place a point source of mass $m$ at position $\mathbf y$ with $r=|\mathbf y|>0$. Averaging its acceleration over the test sphere gives
$$
\langle\mathbf g_{\mathbf y}\rangle_R=Gm
\begin{cases}
\mathbf y/R^3, & r<R,\\
\mathbf y/r^3, & r\ge R.
\end{cases}
$$
To see this, interchange source and target in Newton's force law. The integral becomes the opposite of the gravitational field of a uniform sphere at the point source, multiplied by $m$ and divided by the mass of that sphere. Newton's shell theorem gives the two branches. The result is linear in the source density. A uniform background in the ideal spherical setup has zero vector contribution by symmetry.

For exterior sources the field at the center indeed equals its average across the test sphere. For interior sources the center force uses $r^{-3}$, not $R^{-3}$, in the vector coefficient. A source at $R/2$ produces a central force **eight times** its contribution to the sphere average. Thus the difference of the two **central force vectors** is sufficient to calculate the shell force, but the cumulative central force is not in general the total sphere-averaged force, even when all sources have been included. Also, subtracting vector contributions inside a norm is not the same operation as subtracting their magnitudes. Both distinctions apply under the same linear velocity–acceleration proportionality used in Eq. 11.

## 2. What the finite-shell ratio can and cannot establish

Write $\mathbf B=\mathbf I+\mathbf O+\mathbf F$ for the linear-theory sum of the interior, the measured shell from $R$ to $S$, and the region farther than $S$. If only $|\mathbf O|/|\mathbf B|$ is known, the reverse triangle inequality gives
$$
\frac{|\mathbf I|}{|\mathbf B|}\ge
\max\left(0,1-\frac{|\mathbf O|}{|\mathbf B|}-\frac{|\mathbf F|}{|\mathbf B|}\right).
$$
There is no positive lower bound from the shell ratio alone. The directional contribution, when all vectors are available, is $\mathbf I\cdot\mathbf B/|\mathbf B|^2$; it is not one minus the magnitude ratio of the selected shell unless additional alignment and truncation conditions hold.

An exact counterexample uses $R=1$, $S=2$, $G=1$, and positive point sources on the same axis. A source of mass $0.9$ at $1.5$ gives a shell contribution of $0.4$. Adding mass $1.2$ at $0.5$ gives the sphere-average total $1$, with an interior contribution of $0.6$. Instead, adding mass $5.4$ at $3$ gives the **same total and same shell vector**, now with **zero** interior contribution. These are tests of the inference, not fits to the CosmicFlows catalogue or claims about how probable the two configurations are.

A direct follow-up would report the three vector terms for the same observers, the residual between their sum and the simulated bulk velocity, and conditional distributions for the internal and unmeasured outer projections. This would test whether the specific selected simulations actually show the suggested interior contribution, without assuming it from the finite-shell ratio.

## Reproduce

Run `python3 check.py` (standard library only). It verifies the examples with exact fractions and independently integrates the point-source potential over the sphere's surface using the divergence theorem. No survey data or simulation output are bundled.

Related primary work: [Watkins et al., *The Origins of the Bulk Flow*](https://doi.org/10.33232/001c.165870) estimates interior/exterior contributions to CosmicFlows with a different partition and a different estimator. The shell theorem is standard; the contribution of this note is the explicit check of the v1 interpretation and its finite-shell counterexample.

**Review status:** AI-assisted repository research, independently replayable but not externally peer reviewed.
