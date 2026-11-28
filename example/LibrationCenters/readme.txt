In these examples, we use Aptidal to converge to an exact libration center of the resonance chain.

See Sect. 3.5 of Couturier et al. (2027) for a presentation of the algorithm.

The examples are:
- 1:2          Two planets. The chain has no 3-planet angle, so the convergence is checked on the sigma angles.
- 1:2:3        Three planets. The family of libration centers can then be followed towards the 2-planet resonances (see main.c).
- 8:10:15      Three planets. Uses dissipation_amp = 2° instead of 18° (see below).
- 3:4:4        Three planets, two of them co-orbital.
- 2:3:6:8      Four planets. The libration center is not at 3-planet angles of 180° (see the readme.txt of the example).
- 3:6:6:8      Four planets, two of them co-orbital.
- 12:15:20:30  Four planets.
- 6:9:15:20    Four planets, close to (close_to_2P1R) and far from (far_from_2P1R) 2-planet resonances.
- 3:6:6:10:20  Five planets, two of them co-orbital.
In 1:2, 8:10:15, 3:4:4, 3:6:6:8, 12:15:20:30 and 3:6:6:10:20, Delta_2P1R = 2 for the innermost pair of planets, the masses are random, between 1.7 and 13 Earth masses,
the eccentricities are random, between 5*10^-4 and 2*10^-3, and the longitudes of the periapses are random.


----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------


An initial condition that generally allows the algorithm to converge is as follows:
- We choose semi-major axes that correspond to all 3-planet angles of the chain having a zero initial time-derivative (e.g. n1-4n2+3n3=0 for 1:2:3)
- We choose eccentricities ~ 10^-3 if Delta_2P1R > 1 and ~ 10^-2 if Delta_2P1R < 1 (Eq. (2) of Couturier et al. (2027)).
- We choose mean longitudes such that all 3-planet angles are initially at 180° if Delta_2P1R > 0, and at 0° if Delta_2P1R < 0 (Eq. (2) of Couturier et al. (2027)).
  The 3-planet angle of planets j, j+1 and j+2 is p*lbd_j - (p+q)*lbd_j+1 + q*lbd_j+2 with p and q coprime integers (e.g. lbd_1 - 4lbd_2 + 3lbd_3 for 1:2:3).
  The co-orbital angles lbd_j - lbd_j+1 are initially at +60° or -60°.

Example for the chain 1:2:3 : (a_1, a_2, a_3) = (1, 1.592687989131013992, 2.0939974918504269351) verifies (using Kepler's third law at negligible masses):
- n_1 - 4n_2 + 3n_3 = 0
- n_1/n_2 = 2.01              --> Far from resonance 1:2 with these masses (Delta_2P1R >~ 1 in Eq. (2) of Couturier et al. (2027))
- n_2/n_3 = 1.507537688442211 --> Far from resonance 2:3 with these masses (Delta_2P1R >~ 1 in Eq. (2) of Couturier et al. (2027))
This is the initial condition of parameters.h in the example 1:2:3, with random ~ 10^-3 eccentricities, random longitudes of the periapses, and mean longitudes
(lbd_1, lbd_2, lbd_3) = (pi, 0, 0), such that lbd_1 - 4lbd_2 + 3lbd_3 = 180° since Delta_2P1R > 0.

From such an initial condition, after the first libration center is found, the family of libration centers can be followed towards or away from 2-planet resonances. See main.c

If the integration time (third argument of LibrationCenterFind) is smaller than the longest fundamental period, the algorithm is likely to diverge regardless of the initial condition.


----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------


At each iteration, LibrationCenterFind integrates the system and filters out the slow terms with a frequency analysis. This works when the 3-planet and co-orbital angles
librate with a small or moderate amplitude. When their amplitude due to slow terms is larger than dissipation_amp (parameters.h, 18° by default), or when they circulate,
LibrationCenterFind adds an artificial dissipation on the degrees of freedom of these angles, which decreases their amplitude. The iterations with dissipation are filtered
as long as the angles librate, and only their final state is kept when the angles circulate. The dissipation is removed when an iteration with dissipation starts
from a filtered point whose amplitude is smaller than dissipation_amp.

No value of dissipation_amp suits all chains. If the filtering alone stalls at an amplitude smaller than dissipation_amp, decreasing dissipation_amp can help.
This is the case for 8:10:15: Frequency analysis filtering stalls around 4.2° for unknown reasons, and dissipation_amp must be decreased below 4° to allow convergence.
This can only be known a posteriori.

When a family of libration centers is followed with LibrationCenterFollow, one of the argument is the desired step d(nI/nJ) for some I and J. However, with the desired step, the initial
amplitude of new points can be too large, preventing convergence. The parameter follow_amp (parameters.h, 22.5° by default) makes sure that steps are small enough to prevent initial
amplitude larger than follow_amp degrees. This parameter supersedes the argument dnInJ. Close to 2-planet resonances, a smaller follow_amp may be needed: for the chain 4:6:9 with
the masses of K2-138 b, c and d, at n1/n2 = 1.50017, steps with an initial amplitude of 30° diverged whereas steps with an initial amplitude of 24° converged.


----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------


Known limitations:
- When the initial eccentricities are far from their correct values (for example if the eccentricities are chosen randomly close to 2-planet resonances),
  the eccentricity jump of the first iteration provokes a significant semi-major axes jump, because the eccentricities are involved in the definition of the action variables
  conjugated to the 3-planet angles (see the transformation displayed by Aptidal). The 3-planet angles can then circulate after the first iteration. The dissipation generally
  restores their libration, but close to a 2-planet resonance with Delta_2P1R < 0 (Delta_2P1R ~ -1), it can push the period ratios across the 2-planet resonance.
  The algorithm then fails, or converges to a libration center with large eccentricities.
- With four planets or more, the dissipation of each 3-planet angles are computed independantly from one another, which can lead to convergence problems.
- For chains without 3-planet or co-orbital angles (two planets), the convergence criterion is computed on the sigma angles. If the libration center is nearly circular
  (e.g. a second-order resonance far from exact commensurability), the sigma angles circulate and the criterion may never be met, even though the algorithm has converged.
