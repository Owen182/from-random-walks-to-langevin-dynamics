# From Random Walks to Langevin Dynamics

**Group Project Assignment — SCPY330 Statistical Mechanics**

Department of Physics, Faculty of Science, Mahidol University

**Authors:** Kanyapak Aphaipan, Thanawat Kaewkao, Kritin Wiwatyothin, Phiyada Thairak

**Submitted to:** Wannapong Triampo  
**Date:** 22 November 2026

> **AI Translation Disclosure:** This report was originally written in Thai as a group project assignment. The English version was translated with the assistance of AI (ChatGPT). The scientific content, derivations, and reported simulation results are retained from the original report.

[LaTeX source](from-random-walks-to-langevin-dynamics.tex)

## Introduction

Random motion is a phenomenon encountered in many physical systems. Although the trajectory of an individual particle cannot be predicted with certainty, the collective behavior of many particles can be described using probability distributions and statistical quantities. In this project, we therefore use numerical simulations to investigate how these statistical properties emerge from random motion and how they change under different system conditions.

We begin with random walks in one, two, and three dimensions, examining position distributions, diffusion, entropy, first-passage time, and recurrence. We also modify the rules of motion to study biased, persistent, and self-avoiding walks. We then connect random walks to Brownian motion and Langevin dynamics to investigate the effects of friction and thermal noise on particle motion and the approach to thermal equilibrium, comparing simulation results with theoretical predictions.


### Objectives

1. Investigate the endpoint probability distribution of a symmetric random walk, compare it with the binomial prediction, and examine rare-event probabilities.
2. Study trajectories in 1D, 2D, and 3D and examine diffusion scaling through the mean, variance, and mean squared displacement (MSD).
3. Investigate how the probability distribution and Shannon entropy evolve with the number of steps, as well as the probability density in two dimensions.
4. Study first-passage time and recurrence to compare the behavior of random walks in different dimensions.
5. Compare ordinary, biased, persistent, and self-avoiding walks to examine the effects of drift, temporal correlation, and path constraints.
6. Simulate Brownian motion and examine the relationship between MSD and time predicted by theory.
7. Simulate Langevin dynamics to study position and velocity distributions, the time evolution of MSD and velocity variance, equipartition, and the effects of numerical discretization.


## Theory

### Random walk

#### From a Single Step to the Endpoint Distribution

Consider a particle starting at $X_0=0$. At each step it moves either right by $+1$ or left by $-1$, each with probability $1/2$, independently of all other steps. For example, two steps produce four equally likely sequences:

$$
\begin{array}{c|cccc}
\text{Path} & RR & RL & LR & LL\\
\hline
X_2 & 2 & 0 & 0 & -2
\end{array}
$$

Each path has probability $1/4$, but two paths end at zero, so $P(X_2=0)=2/4$. The idea is to choose an endpoint of interest and count the number of paths that terminate there.

If the particle takes $n$ steps, of which $k$ are to the right, the other $n-k$ steps must be to the left. Its final position is therefore

$$
x=k-(n-k)=2k-n,\qquad k=\frac{n+x}{2}.
$$

We must choose which $k$ of the $n$ steps go to the right, giving $\binom{n}{k}$ possible sequences. Each sequence has probability $(1/2)^n$ because the directions of individual steps are independent. Hence,

$$
p_n(x)=P(X_n=x)
        =2^{-n}\binom{n}{(n+x)/2}.
$$

This formula applies when $(n+x)/2$ is an integer between $0$ and $n$. For example, after 12 steps, the particle can end only at even-numbered positions between $-12$ and $12$.

For $M$ particles, we proceed in two stages. First, the probability that all particles finish at a specified position $x$ is $p_n(x)^M$, since their walks are independent. We then sum over all possible positions $x$, since there can be only one common endpoint in a given trial:

$$
P(\text{all }M\text{ walkers finish together})
  =\sum_x p_n(x)^M.
$$

For example, after one step, ten particles can finish together in only two ways: all move right or all move left. The probability is therefore $2(1/2)^{10}=1/512$. For multiple steps, we multiply and sum in the same way, but the probabilities of the individual endpoints are no longer equal.

#### Mean, Variance, and MSD

$\mathbb{E}[X]$ is the average expected over repeated trials. If half the particles end at $+2$ and the other half at $-2$, then $\mathbb{E}[X]=0$, even though all particles are away from their starting point. We therefore square the displacement before averaging, so that leftward and rightward displacements do not cancel:

$$
\mathrm{MSD}=\mathbb{E}[(X-X_0)^2].
$$

In this study, $X_0=0$, so the MSD is $\mathbb{E}[X^2]$. The variance, on the other hand, measures the spread around the mean position $\mu=\mathbb{E}[X]$:

$$
\begin{aligned}
    \operatorname{Var}(X)
      &=\mathbb{E}[(X-\mu)^2]\\
      &=\mathbb{E}[X^2]-2\mu\mathbb{E}[X]+\mu^2\\
      &=\mathbb{E}[X^2]-\mu^2.
  \end{aligned}
$$

These two quantities are equal when $\mu=0$. In the presence of drift, $\mathrm{MSD}=\operatorname{Var}(X)+\mu^2$. The MSD thus reflects both the spread around the mean and the displacement of the mean itself from the starting point.

#### Why the MSD Equals the Number of Steps

Write the position after $n$ steps as $X_n=\xi_1+\cdots+\xi_n$, where $\xi_j$ denotes the $j$th step. For a symmetric walk, each step satisfies $\mathbb{E}[\xi_j]=0$ and $\mathbb{E}[\xi_j^2]=1$. First, consider the square of the displacement for two steps:

$$
\mathbb{E}[(\xi_1+\xi_2)^2]
  =\mathbb{E}[\xi_1^2]+2\mathbb{E}[\xi_1\xi_2]+\mathbb{E}[\xi_2^2].
$$

Because the two steps are independent, $\mathbb{E}[\xi_1\xi_2]=\mathbb{E}[\xi_1]\mathbb{E}[\xi_2]=0$. For $n$ steps, the cross terms vanish for the same reason:

$$
\mathbb{E}[X_n^2]
  =\sum_{j=1}^n \mathbb{E}[\xi_j^2]
   +2\sum_{i<j}\mathbb{E}[\xi_i\xi_j]
  =n.
$$

Here, $n$ is the mean *squared displacement*. The root-mean-square displacement therefore scales as $\sqrt{n}$.

In $d$ dimensions, each step selects one of the $d$ coordinate axes symmetrically. Along a particular axis, the displacement is $\pm1$ if that axis is selected, and $0$ if the particle moves along another axis. The mean squared displacement per axis per step is therefore $1/d$. After $n$ steps, the variance along each axis is $n/d$. Summing over all axes again gives $\mathbb{E}[|\mathbf X_n|^2]=n$.

For a biased walk, let $p$ be the probability of moving to the right. A single step has mean $p-(1-p)=2p-1$ and variance $1-(2p-1)^2$, since $\xi_j^2=1$ as before. As long as the steps remain independent, the mean and variance of their sum are

$$
\mathbb{E}[X_n]=n(2p-1),\qquad
  \operatorname{Var}(X_n)=n\bigl[1-(2p-1)^2\bigr].
$$

For a persistent walk, consecutive steps are more likely to occur in the same direction. The independence assumption no longer holds, and the cross terms that vanished in the symmetric walk now contribute to the MSD.

### Brownian motion

#### From the Number of Steps to Time

If each step has length $\ell$ and takes time $\Delta t$, then after time $t=n\Delta t$, the random-walk result gives

$$
\mathrm{MSD}=n\ell^2=\frac{t}{\Delta t}\ell^2.
$$

If we decrease $\Delta t$ while keeping the step length unchanged, the particle takes more steps in the same time interval and its MSD increases. To keep the rate of spreading constant, we must reduce $\ell$ so that $\ell^2$ is proportional to $\Delta t$. For standard Brownian motion, we choose the scaling $\ell^2=\Delta t$, which gives $\mathrm{MSD}=t$.

#### Why the Code Uses $\sqrt{\Delta t}\,Z$

To simulate standard Brownian motion, we use Gaussian increments that are independent over non-overlapping time intervals. Let $W_t$ be the position at time $t$. The displacement over an interval $\Delta t$ has zero mean and variance $\Delta t$. If we start with $Z_j\sim\mathcal N(0,1)$ and multiply it by a constant $c$, the variance of $cZ_j$ is $c^2$. We therefore choose $c=\sqrt{\Delta t}$:

$$
\Delta W_j=W_{t_{j+1}}-W_{t_j}
       =\sqrt{\Delta t}\,Z_j,\qquad t_j=j\Delta t.
$$

Starting from $W_0=0$, the position at time $t=n\Delta t$ is the sum of $n$ increments. Each has zero mean, and their variances can be added because they are independent. Hence,

$$
\mathbb{E}[W_t]=0,\qquad \operatorname{Var}(W_t)=n\Delta t=t,\qquad
  \mathrm{MSD}(t)=t.
$$

The sum of Gaussian increments is also Gaussian, so $W_t\sim\mathcal N(0,t)$ for $t>0$. In this notation, the second parameter denotes the variance.

### Langevin dynamics

#### Starting from Newton's Law

In the Brownian model, we sample changes in position directly. In the Langevin model, the velocity determines the displacement through $dx=v\,dt$. Consider a particle of mass $m$ subject to a drag force $-\gamma v$, where $\gamma>0$. The negative sign indicates that drag acts opposite to the velocity. Newton's law gives

$$
m\frac{dv}{dt}=-\gamma v,\qquad
  a=\frac{\gamma}{m},\qquad
  \frac{d}{dt}\left(e^{at}v\right)=0.
$$

Therefore, $v(t)=v_0e^{-at}$, and $1/a=m/\gamma$ is the characteristic time scale over which the particle loses memory of its initial velocity.

If the particle is in a thermal bath, collisions with surrounding molecules also transfer momentum to it randomly. We represent the effect of these collisions over a short interval by a Brownian increment $\Delta W$ and use $b$ to determine the magnitude of its contribution to the velocity. In continuous time this becomes

$$
dx=v\,dt,\qquad dv=-av\,dt+b\,dW_t.
$$

Over the interval $\Delta t$, the first term in $dv$ is approximated by $-av\Delta t$, while the random term has zero mean and variance $b^2\Delta t$. Here, we use the same rule as in the Brownian simulation: $\Delta W=\sqrt{\Delta t}\,Z$.

#### From Noise Kicks to Velocity Variance

Suppose a noise kick of magnitude $b\,\Delta W_s$ occurs at time $s$. By time $t$, friction reduces the contribution of this kick by a factor of $e^{-a(t-s)}$, according to the solution of the equation with drag alone. Thus, starting from $v_0=0$, we obtain the velocity by summing the contributions of all kicks:

$$
v(t)\approx \sum_j b e^{-a(t-s_j)}\Delta W_j
  \quad\longrightarrow\quad
  v(t)=b\int_0^t e^{-a(t-s)}\,dW_s.
$$

The integral with respect to $dW_s$ represents the limit of a weighted sum of Brownian increments. The same result can be obtained using the integrating factor, from $d(e^{at}v)=b e^{at}\,dW_t$.
$d(e^{at}v)=b e^{at}\,dW_t$

Each kick has zero mean, so $\mathbb{E}[v(t)]=0$. To find the variance, we square the weight of each kick and add their variances because the Brownian increments are independent:

$$
\begin{aligned}
  \operatorname{Var}(v(t))
    &=\lim_{\Delta t\to 0}
      \sum_j b^2e^{-2a(t-s_j)}\Delta t\\
    &=b^2\int_0^t e^{-2a(t-s)}\,ds\\
    &=\frac{b^2}{2a}\left(1-e^{-2at}\right).
  \end{aligned}
$$

The final line follows by substituting $u=t-s$ and integrating $e^{-2au}$ from $u=0$ to $u=t$. The denominator $2a$ thus arises from integrating the exponential after its weight has been squared.

#### Using Equipartition to Determine the Noise Strength

At long times, $e^{-2at}\to 0$, and the preceding expression gives $\operatorname{Var}(v)=b^2/(2a)$. At thermal equilibrium, the equipartition theorem states that the average kinetic energy per coordinate axis is $\tfrac12 k_BT$. Hence,

$$
\frac12m\mathbb{E}[v^2]=\frac12k_BT
  \quad\Longrightarrow\quad
  \operatorname{Var}(v)=\frac{k_BT}{m},
$$

Using the fact that the mean velocity is zero, we equate the two variance expressions and substitute $a=\gamma/m$ to obtain

$$
\frac{b^2}{2a}=\frac{k_BT}{m}
  \quad\Longrightarrow\quad
  b=\frac{\sqrt{2\gamma k_BT}}{m}.
$$

In other words, we choose the noise strength so that, at equilibrium, the random force supplies energy at the same average rate at which friction dissipates it.

#### From Velocity to Position MSD

For the position, consider again a single noise kick at time $s$. At an intermediate time $u$ between $s$ and $t$, this kick still contributes to the velocity by
$b e^{-a(u-s)}\Delta W_s$
The resulting displacement contribution is therefore obtained by integrating this part of the velocity from $s$ to $t$:

$$
b\Delta W_s\int_s^t e^{-a(u-s)}\,du
   =\frac{b}{a}\bigl(1-e^{-a(t-s)}\bigr)\Delta W_s.
$$

We now know the weight of a kick at time $s$ when summing its contributions to the position. With $x_0=v_0=0$, we can write

$$
x(t)=\frac{b}{a}\int_0^t \bigl(1-e^{-a(t-s)}\bigr)\,dW_s.
$$

Each increment has zero mean, so the mean position is also zero. The MSD therefore equals the variance. Squaring the weights as we did for the velocity and substituting $u=t-s$ gives

$$
\begin{aligned}
  \mathrm{MSD}(t)
    &=\frac{b^2}{a^2}\int_0^t (1-e^{-au})^2\,du\\
    &=\frac{b^2}{a^2}\int_0^t
        \bigl(1-2e^{-au}+e^{-2au}\bigr)\,du\\
    &=\frac{b^2}{a^2}\left[
        t-\frac{2(1-e^{-at})}{a}
        +\frac{1-e^{-2at}}{2a}
      \right].
\end{aligned}
$$

Both $x(t)$ and $v(t)$ are weighted sums of Gaussian increments and are therefore Gaussian distributed. We use their zero means and the variances just derived to construct theoretical curves for comparison with the histograms.

When $t$ is much greater than $1/a$, the terms other than $t$ in the brackets approach constants. The slope of the MSD therefore approaches
$b^2/a^2=2k_BT/\gamma$
The velocity variance can approach a constant even as the position continues to accumulate displacements from the velocity.

## Simulation

All trajectories start at the origin. At each step, we calculate the MSD as the average of $x^2$ and the variance as $\overline{x^2}-\bar{x}^{\,2}$. Recording both quantities allows us to distinguish between the widening of the ensemble and the movement of its mean position.

| Experiment | Setup |
| --- | --- |
| Endpoint | 10 particles per trial, 12 steps each, 10,000 trials |
| Trajectories | 6 trajectories per dimension, 1,200 steps each, in 1D, 2D, and 3D |
| Diffusion | 2,500 trajectories, 600 steps, recorded every 10 steps |
| Density and entropy | 16,000 trajectories in 1D at steps 4, 16, 64, and 256; and 18,000 trajectories in 2D at step 160 |
| First passage / return | 2,500 trajectories targeting $+10$ within 4,000 steps; and 900 trajectories per dimension for returns to the origin within 2,500 steps |
| Modified walks | 1,800 trajectories per type, 600 steps, with $p_{\mathrm{right}}=0.65$ or $p_{\mathrm{keep}}=0.90$ |
| Self-avoiding | 8 trajectories per type in 2D, up to 250 steps |
| Brownian | 100 trajectories up to $t=1$, using $\Delta t=0.01$ |
| Langevin | 10,000 particles up to $t=10$, using $\Delta t=0.01$ and $m=\gamma=k_BT=1$ |

In the Langevin simulation, we set $x_0=v_0=0$ and use the Euler–Maruyama method, updating the position using the velocity $v_j$ at the beginning of each interval:

$$
x_{j+1}=x_j+v_j\Delta t,\qquad
  v_{j+1}=(1-a\Delta t)v_j+b\sqrt{\Delta t}\,Z_j.
$$


## Results and Discussion

### Endpoint Distribution and Rare Events

![Figure 1: Endpoint distribution of a symmetric random walk after 12 steps, compared with the binomial prediction.](figures/00_endpoint_distribution.png)

*Figure 1. Endpoint distribution of a symmetric random walk after 12 steps, compared with the binomial prediction.*

We begin by simulating a symmetric random walk in one dimension. Ten particles start at the same position, each taking 12 steps, and the experiment is repeated 10,000 times. The results in Figure 1 show that the endpoint distribution closely resembles the binomial distribution predicted by theory. The probability that one particle ends at the origin is 0.225640, compared with the theoretical value of 0.225586. Moreover, particles can end only at even-numbered positions, because each step changes their position by exactly one unit.

However, when we consider the event in which all ten particles end at the same position, no such event is observed in the simulations. The theoretical probability of this event is nevertheless nonzero and can be calculated as


$$
P_{\mathrm{same}}
=\sum_x p_{12}(x)^{10}
\approx 4.9\times10^{-7}.
$$


Thus, over 10,000 trials, the expected number of occurrences is only approximately 0.005. This illustrates a limitation of Monte Carlo simulation: failing to observe an event does not imply that it is impossible. Instead, the number of samples may be too small relative to the probability of the event. Theoretical calculations therefore remain important, particularly when studying rare events, even when large numbers of particles can be simulated.


### Random Walk Trajectories and Diffusion Scaling

![Figure 2: Examples of random walk trajectories in one, two, and three dimensions.](figures/01_trajectories.png)

*Figure 2. Examples of random walk trajectories in one, two, and three dimensions.*

![Figure 3: Mean squared displacement and variance from 2,500 random walks, compared with the theoretical scaling law.](figures/02_diffusion_scaling.png)

*Figure 3. Mean squared displacement and variance from 2,500 random walks, compared with the theoretical scaling law.*

Figure 2 shows examples of random-walk trajectories in one, two, and three dimensions. Each path differs according to the randomly selected directions of its steps. Increasing the number of dimensions allows particles to move along more coordinate axes, producing more complex trajectories. However, for a model in which every step has the same unit length, theory predicts that the total mean squared displacement remains equal to the number of steps, regardless of dimension:


$$
\mathbb E[|\mathbf X_n|^2]=n.
$$


To investigate this behavior statistically, we simulate 2,500 random-walk trajectories, each consisting of 600 steps, and calculate the mean, variance, and MSD as functions of the number of steps. The results in Figure 3 show that the MSD increases approximately along the theoretical line $\mathrm{MSD}(n)=n$, while the variance is close to the MSD because the mean displacement of a symmetric random walk is near zero.

Considering the scaling law


$$
\mathrm{MSD}(n)\propto n^\alpha,
$$


theory predicts $\alpha=1$ for ordinary diffusion. This means that although individual particle positions are random and cannot be predicted with certainty, the statistical behavior of the ensemble can be described by a simple mathematical relationship.

This illustrates a central idea in statistical mechanics: microscopic randomness does not necessarily imply the absence of patterns at the macroscopic level. When many particles are considered together, statistical quantities such as MSD can describe the behavior of the system even without knowing individual particle trajectories in advance.


### Probability Distribution and Entropy

![Figure 4: Evolution of the endpoint probability distribution and discrete Shannon entropy at different numbers of steps.](figures/03_distribution_entropy.png)

*Figure 4. Evolution of the endpoint probability distribution and discrete Shannon entropy at different numbers of steps.*

![Figure 5: Two-dimensional endpoint probability distribution after 160 steps. The contours are smoothed for visualization.](figures/03_density_contour.png)

*Figure 5. Two-dimensional endpoint probability distribution after 160 steps. The contours are smoothed for visualization.*

In addition to studying the spread through the MSD, we examine how the endpoint probability distribution changes as the number of steps increases from 4 to 16, 64, and 256. As shown in Figure 4, the distributions tend to broaden with an increasing number of steps, and their shapes begin to approach a Gaussian distribution, as expected from the central limit theorem.

To quantify the uncertainty in the endpoint position, we calculate the discrete Shannon entropy


$$
H(n)=-\sum_x p_n(x)\log p_n(x).
$$


The simulation results show that entropy increases with the number of steps in the cases studied. This can be interpreted as an increase in the uncertainty about the particle's final position as the walk becomes longer, even though the probability of each endpoint can still be calculated from the binomial distribution.

For the two-dimensional simulation, Figure 5 shows the endpoint probability distribution after 160 steps. The theoretical variance along each axis is 80, because the particle chooses a coordinate axis symmetrically at each step. Gaussian smoothing is applied only to the displayed contours to make the shape of the distribution clearer; the smoothed data are not used to calculate probabilities.

It is interesting that, although the rule for each step consists merely of choosing a direction at random, the accumulation of many steps produces an increasingly systematic distribution. However, the entropy calculated here is the Shannon entropy of the endpoint position, not a direct measure of thermodynamic entropy production.


### First-Passage Time and Recurrence

![Figure 6: Distribution of observed first-passage times and the survival probability for a target at x=10.](figures/04_first_passage.png)

*Figure 6. Distribution of observed first-passage times and the survival probability for a target at $x=10$.*

In this experiment, we investigate how many steps a particle takes to reach position $+10$ for the first time. We simulate 2,500 symmetric random-walk trajectories, with a maximum of 4,000 steps each. The results show that 87.80% of trajectories reach the target within the allowed number of steps. Among those that reach the target, the mean hitting time is approximately 459.6 steps.

This result is particularly interesting in light of the theory of one-dimensional symmetric random walks, which states that a particle eventually reaches position $+10$ with probability one, yet the expected first-passage time is infinite:


$$
P(T_{10}<\infty)=1,
\qquad
\mathbb E[T_{10}]=\infty.
$$


This relationship illustrates that an event occurring almost surely does not necessarily have a finite expected waiting time. Some trajectories may take so long that the theoretical expectation fails to converge, even though the probability of eventually reaching the target is one.

In our simulation, some trajectories do not reach the target within 4,000 steps, consistent with a long waiting-time tail. However, the mean of 459.6 steps applies only to trajectories that reach the target within the specified limit. It is therefore not the expected first-passage time of the full stochastic process and cannot directly establish the divergence of the expectation.

![Figure 7: Estimated probability of returning to the origin within a finite number of steps in different dimensions.](figures/04_recurrence.png)

*Figure 7. Estimated probability of returning to the origin within a finite number of steps in different dimensions.*

We further investigate how dimension affects recurrence by recording whether each particle returns to the origin within 2,500 steps. The observed return fractions are 0.981, 0.706, and 0.341 for 1D, 2D, and 3D, respectively.

These differences are consistent with the theoretical result that a symmetric lattice random walk in one and two dimensions has an eventual return probability of one, whereas in three dimensions the probability is less than one. Increasing dimension therefore changes not only the geometry of the trajectories but also a fundamental property of the stochastic process. The simulation estimates the probability of returning within a finite time, rather than the eventual return probability itself.


### Effects of Drift and Correlation on Random Walks

![Figure 8: Comparison of mean displacement, MSD and variance for ordinary, biased and persistent random walks.](figures/05_modified_walks.png)

*Figure 8. Comparison of mean displacement, MSD and variance for ordinary, biased and persistent random walks.*

To investigate the effect of changing the assumptions about step directions, we compare a symmetric random walk with two modified models: a biased walk, in which the probability of moving right exceeds that of moving left, and a persistent walk, in which particles tend to continue in the same direction.

For the biased walk with $p=0.65$, theory predicts a mean displacement of $0.30n$ and a variance of $0.91n$. The mean squared displacement is therefore


$$
\mathrm{MSD}(n)
=\mathrm{Var}(X_n)+\mathbb E[X_n]^2
=0.91n+0.09n^2.
$$


At 600 steps, the simulation gives a mean displacement of 179.64 and a variance of 540.53, close to the theoretical values of 180 and 546, respectively. The MSD is 32812.26, compared with the theoretical value of 32946.

Notably, the MSD of the biased walk increases rapidly because of the term proportional to $n^2$, whereas the variance continues to increase linearly with the number of steps. This shows that the growth in MSD comes not only from the spread around the mean position but also, to a substantial extent, from the drift of the ensemble. When investigating particle diffusion, examining MSD alone can therefore lead to a misleading interpretation, especially when the mean displacement is nonzero.

In contrast, the persistent walk has an MSD of approximately 5182.66 after 600 steps, compared with 580.47 for the ordinary walk, even though its mean displacement remains close to zero. This difference arises from correlations between successive steps. As particles tend to continue in the same direction, the cross terms in the MSD calculation no longer vanish as they do for independent steps.

Together, these results show that drift and temporal correlation can increase the MSD through different mechanisms. A biased walk shifts the mean position away from the origin, whereas a persistent walk increases the spread through correlations between steps without necessarily producing a substantial nonzero ensemble mean.


### Self-Avoiding Random Walk

![Figure 9: Comparison of ordinary random walks and kinetic-growth self-avoiding walks on a square lattice.](figures/06_self_avoiding.png)

*Figure 9. Comparison of ordinary random walks and kinetic-growth self-avoiding walks on a square lattice.*

In this experiment, we modify the rules of the ordinary random walk so that a particle may move only to a position it has not visited before. If no unvisited neighboring position is available, the trajectory terminates immediately.

We simulate eight self-avoiding trajectories with a maximum length of 250 steps. All trajectories terminate before reaching this limit, with lengths ranging from 37 to 188 steps. This demonstrates that introducing constraints on step directions can produce path trapping even when the simulated space is unbounded.

However, our algorithm implements a kinetic-growth self-avoiding walk, which randomly chooses from the unvisited neighboring positions at each step. It therefore does not assign equal probabilities to all self-avoiding trajectories of the same length. The results are better suited to illustrating path constraints and trapping than to directly inferring the scaling properties of uniformly sampled self-avoiding walks.


### Brownian Motion and Continuous-Time Diffusion

After exploring discrete random walks, we use Gaussian increments to simulate standard Brownian motion, defined by


$$
\Delta W=\sqrt{\Delta t}\,Z,
\qquad Z\sim\mathcal N(0,1).
$$


We use 100 trajectories and divide the time interval up to $t=1$ into 100 steps. The simulation yields a final MSD of 1.00231 and a variance of 0.98555, both close to their theoretical value of 1:


$$
\mathbb E[W_t^2]=t.
$$


This relationship follows from setting the variance of each increment equal to $\Delta t$. When independent increments are summed, the variance increases with elapsed time. The results demonstrate the importance of the scaling of random increments when connecting random walks to continuous-time Brownian motion.

Although the MSD is close to the theoretical prediction, the sample mean and variance are still subject to statistical fluctuations because the number of samples is finite. We should therefore not expect the simulation to reproduce the theoretical values exactly every time, particularly with a small number of trajectories.


### Langevin Dynamics and Thermal Equilibrium

![Figure 10: Langevin position trajectories and final position distribution at t=10.](figures/position_distribution.png)

*Figure 10. Langevin position trajectories and final position distribution at $t=10$.*

![Figure 11: Final velocity distribution compared with the continuous-time Gaussian prediction.](figures/velocity_distribution.png)

*Figure 11. Final velocity distribution compared with the continuous-time Gaussian prediction.*

In the final part of the study, we investigate Langevin dynamics to describe particle motion under the influence of friction and thermal noise. We simulate 10,000 particles with $m=\gamma=k_BT=1$ and a time step of $\Delta t=0.01$.

At time $t=10$, the simulated position variance is 16.8838, compared with the theoretical value of 17.0002. The velocity variance is 0.9987, compared with the theoretical value of 1.0000. The relative errors are approximately 0.685% and 0.130%, respectively. The shapes of the final distributions also closely resemble the Gaussian predictions derived from the Langevin equation.

![Figure 12: Time evolution of velocity variance and position MSD compared with continuous-time theoretical predictions.](figures/equilibrium_evolution.png)

*Figure 12. Time evolution of velocity variance and position MSD compared with continuous-time theoretical predictions.*

To investigate the time-dependent behavior, we calculate the velocity variance and position MSD from the particle ensemble, as shown in Figure 12. The results indicate that the velocity variance tends toward the constant predicted by the equipartition theorem:


$$
\mathrm{Var}(v)\longrightarrow\frac{k_BT}{m},
$$


Meanwhile, the position MSD continues to increase with time because the particle position accumulates the contributions of its velocity throughout the motion, even after the velocity distribution approaches a stationary state.

This illustrates that thermal equilibrium does not mean that particles stop moving. Rather, the velocity distribution can reach a stationary state through a balance between energy dissipated by friction and energy supplied by random noise, while the particles continue to diffuse through space.

The simulation also uses the Euler–Maruyama method to approximate the Langevin equation in discrete time, which can introduce numerical discretization error. The stationary velocity variance of this method is


$$
\mathrm{Var}_{\mathrm{EM}}(v)
=\frac{b^2\Delta t}{1-(1-a\Delta t)^2}.
$$


For the parameters used in this study, this equation gives approximately 1.0050, which is about 0.5% higher than the continuous-time equilibrium value of 1. Thus, discrepancies between simulation and theory may arise not only from finite sampling but also from the numerical approximation. Reducing the time step and comparing simulations at different resolutions is one way to examine the convergence of the numerical method in future work.


## Conclusion

In this study, we began with random walks governed by simple rules and used numerical simulations to investigate how the statistical behavior of particles changes when the number of steps, dimensionality, or assumptions concerning step directions are varied.

The results show that, although individual trajectories cannot be predicted with certainty, the collective behavior of many particles can be described through probability distributions, variance, and mean squared displacement. Furthermore, experiments with biased and persistent walks demonstrate that drift and correlation can modify MSD through different mechanisms, highlighting the importance of selecting statistical quantities appropriate to the property under investigation.

Extending the analysis from random walks to Brownian motion and Langevin dynamics reveals the relationship between stochastic motion, friction, thermal noise, and thermal equilibrium. The Langevin simulation supports the result that the velocity distribution can approach equilibrium while the position MSD continues to increase with time.

Overall, the most important outcome of this project is not merely to verify that simulation results agree closely with theoretical predictions, but to understand how predictable statistical behavior emerges from microscopic randomness and how strongly that behavior depends on the assumptions of the models used.


## Code and figures

[Project repository](https://github.com/Owen182/langevin-to-financial-markets). The original Thai report references commit [149648b](https://github.com/Owen182/langevin-to-financial-markets/commit/149648b). The figures included in this repository are copies from the later snapshot [1471808](https://github.com/Owen182/langevin-to-financial-markets/commit/1471808474e61cbf94048c1d6293f247da15c9d2); the reported numerical results have not been changed.
The original report also mentions a Brownian-motion plot generated separately with seed 330. That plot and its caption are not included in the supplied LaTeX source.
