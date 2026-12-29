# Corners in the cost of moving two elastic rods

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)

Two free rods with different wave speeds receive the same axial end force. Both must move by one unit and come to rest without any residual vibration. How much can one save on integrated squared force by extending the deadline?

The answer changes abruptly at certain combinations of the two round-trip times. When their ratio is irrational, the first part of the cost curve consists of straight segments. Farther along there is a whole interval in which both upward and downward jumps of slope occur densely.

## What we prove

For round-trip times $0<A<B$ with irrational ratio, the shortest deadline is $A+B$. Write $d$ for the extra time. Everywhere for $d>0$ the normalized cost has strictly negative one-sided slopes. Their changes are entirely accounted for by a locally absolutely summable collection of jumps at times $mA+nB$, with $m,n$ integers.

We determine the exact corner set for $0<d<2B-A$. In particular, from $B$ up to $2B-A$ every such combination gives a corner. Every sufficiently late interval of any prescribed positive length contains jumps of both signs. Both slopes are asymptotic to $-36(AB)^2/d^4$.

\begin{center}
\includegraphics[width=.90\linewidth]{cost.pdf}
\end{center}

Finite-bin example with periods $55/89$ and $1$. The horizontal axis is extra time, with a dashed line at one. The irrational case is treated in the proof.

## Open question

Must every $d=mA+nB\ge 2B-A$ also be a corner? A precise equivalent question about the inverse of a positive operator on an infinite lattice strip is given in Section 4. The accompanying checker bounds individual entries of this inverse with rational arithmetic.

\newpage

# 1. Mechanics and normalization

Use the material coordinate $0\le x\le1$ and units in which each rod has mass one. For each round-trip time $P=A,B$ put $c=2/P$. The displacement $u$ obeys
$$
 u_{tt}=c^2u_{xx},\qquad -c^2u_x(0,t)=F(t),\qquad u_x(1,t)=0.
$$
Each rod starts undeformed and at rest. At deadline $T$ require $u(\cdot,T)=1$ and $u_t(\cdot,T)=0$. The two drives use the same real signal $F\in L^2(0,T)$, zero outside this interval. The rods are mechanically separate.

Take energy solutions, equivalently the cosine modes of the weak equation. The constant mode has acceleration $F$. Each mode $\sqrt2\cos(k\pi x)$, $k\ge1$, is a forced oscillator of angular frequency $2\pi k/P$ with input $\sqrt2 F$. The modal energy sums are finite by Parseval after folding the force up to the observation time into a period $P$. This also gives continuity of the energy state by approximation with smooth inputs.

Thus the exact constraints are
$$
 \int F=0,\qquad -\int tF(t)\,dt=1,\qquad
 \widehat F(2\pi k/P)=0
 \quad(k\in\mathbb Z\setminus\{0\},\ P=A,B), \tag{1}
$$
where $\widehat F(\omega)=\int e^{-i\omega t}F(t)\,dt$. Our normalized cost is
$$
 J(d)=(AB)^2\min\int F^2,\qquad d=T-A-B.
$$
For $d\ge0$ the minimum will exist and be unique. The constant factor removes a common scale in the difference representation. Either the physical or the normalized cost gives the same corner times.

\newpage

# 2. The difference representation

Write $\Delta_P u(t)=u(t)-u(t-P)$, $D=\Delta_A\Delta_B$. The Fourier conditions including zero mean are equivalent to zero periodizations for both periods by uniqueness of Fourier series.

**Claim.** Every feasible force has $T\ge A+B$. For $d\ge0$ the full family is
$$
 AB F=DV,\qquad V(t)=0\ \ (t<0),\qquad V(t)=1\ \ (t>d), \tag{2}
$$
with arbitrary $L^2$ data on $(0,d)$. Equalities of functions are understood almost everywhere.

Indeed put $f=AB F$ and $g(t)=\sum_{j\ge0}f(t-jA)$. Then $f=\Delta_Ag$. Zero periodization makes $g$ vanish for $t>T-A$ as well as for $t<0$. Thus $\int g=B$, using the moment in (1). At every nonzero harmonic of period $B$ the multiplier of $\Delta_A$ is nonzero by irrationality. Hence the $B$-periodization of $g$ is the constant one. Its support must span at least $B$ in length. This proves the time bound, and $V(t)=\sum_{j\ge0}g(t-jB)$ gives (2).

Conversely, let $H_0$ be the unit step at zero. Then $DH_0$ equals the indicator of $(0,A)$ minus that of $(B,A+B)$. It has zero periodizations and first moment $-AB$. The compactly supported correction $D(V-H_0)$ has both periodizations and first moment zero. This proves the converse. The inverse sums give uniqueness of $V$.

It follows that $J(d)=\min\|DV\|_2^2$ with exterior data as in (2), and $J(0)=2A$. The cost tends to zero as $d$ increases. In fact $J(d)\sim12(AB)^2/d^3$. The lower bound is Cauchy–Schwarz applied to (1) with $t-T/2$. For the upper bound take $V=3(t/d)^2-2(t/d)^3$ on the free interval. Since $DV$ is the convolution of $V''$ with the indicators of $(0,A)$ and $(0,B)$, its squared norm is at most $(AB)^2\|V''\|_2^2=12(AB)^2/d^3$.

\newpage

# 3. A uniform inverse and its traces

Let $L=D^*D$. On either the real line or any translate of $\Gamma=\mathbb Z A+\mathbb Z B$ with counting measure, the formula is
$$
 (Lu)(t)=\sum_{i,j=-1}^1 c_i c_j u(t+iA+jB),
 \qquad c_0=2,\quad c_{-1}=c_1=-1. \tag{3}
$$
For any interval $I$ of length at most $R$ with either choice of endpoint inclusion, let $L_I$ denote compression by zero extension outside $I$. Then
$$
 \gamma I_{\rm op}\le L_I\le16 I_{\rm op},\qquad
 \gamma=(N_A N_B)^{-2},\quad
 N_A=\lfloor R/A\rfloor+1,\quad N_B=\lfloor(R+A)/B\rfloor+1.
 \tag{4}
$$
Indeed summing the backward shifts of $\Delta_Au$ recovers $u$ on $I$ with at most $N_A$ terms. The support of $\Delta_Au$ lies in an interval of length $R+A$, so the second sum needs at most $N_B$ terms. The argument on the lattice is identical. Irrationality gives a distinct site for each integer pair.

Consequently (2) has a unique minimizer $V_d$ given by $LV_d=0$ on $(0,d)$. For the exterior constants a convenient particular extension is $H_0$. The correction supported in $I=(0,d)$ is
$$
 V_d-H_0=-\frac1{16}\sum_{k=0}^\infty
  (I_{\rm op}-L_I/16)^k (LH_0)|_I. \tag{5}
$$
The same prescription works with any endpoint convention, also on a lattice translate, specifying zero on the left exterior and one on the right. If zero itself is an exterior site, take the reference step to have value zero there. The result is independent of how the reference values inside are chosen, provided the forcing is adjusted accordingly. Use the series with the stated reference step for all bounds below.

\newpage

## Locality and jumps

In (5) put $\eta=1-\gamma/16<1$. The $k$-th power has norm at most $\eta^k$. On a lattice its row at a site uses at most $(2k+1)^2$ entries, since each of the two integer offsets is at most $k$ in magnitude. The sum of their absolute values is at most $(2k+1)\eta^k$ by Cauchy–Schwarz. The forcing in (5) is bounded by 16 pointwise. Thus the series converges uniformly over sites and interval placements for fixed $R$.

On a dense lattice strip the bounded step forcing may have infinite squared sum. The row estimate gives convergence of the inverse series in operator norm on bounded sequences, hence the unique bounded solution. Varying only two boundary values changes the interior forcing at finitely many sites. The resulting difference is then given by the same inverse on square-summable sequences, as used for the Schur complements below.

This row argument applies to the line series as well. At a given $t$, every finite sum is exactly the expression on $t+\Gamma$ using the same inclusions. This gives a representative of the $L^2$ correction, because the finite sums are the usual compressed powers pointwise away from their breakpoints.

For fixed $d$ the $k$-th term as a function of $t$ is a step function with at most $O((k+2)^2)$ breakpoints. Membership in the interval and the reference step are tested only at offsets $iA+jB$ with $|i|,|j|\le k+1$. The variation is bounded by a constant times $(k+2)^3\eta^k$, ignoring the arbitrary values at isolated points. Hence $V_d$ and $DV_d$ are of bounded variation and their distributional derivatives consist only of point masses. This follows also by absolute convergence of the series of derivatives in total variation.

The same reasoning applies when evaluating a trace at the right endpoint on the lattice $d+\Gamma$, varying $d$ over a compact interval in $[0,\infty)$. With fixed inclusion rules the only switches occur at $d\in\Gamma$. The same conclusions hold at the left endpoint, as well as for diagonal inverse entries by replacing the forcing in the series by a unit vector. Products of bounded such traces are again of this kind, by multiplying their absolutely convergent series in the bounded variation norm.

\newpage

## Moving the deadline

For $0\le d<e$ the difference $V_e-V_d$ is supported in $[0,e]$. Expanding the difference of squared norms and using both interior equations gives the exact identity
$$
 J(e)-J(d)=\int_d^e (V_e(t)-1)(LV_d)(t)\,dt. \tag{6}
$$
In particular $J$ is locally Lipschitz by (5).

To compute one-sided slopes at $d>0$, use the lattice $d+\Gamma$ with interior sites $0<t<d$. The endpoint $d$ is a site, while zero is a site only if $d\in\Gamma$. On the exterior use the prescribed constants. At a site called *free* impose $LV=0$ there as well. At an endpoint called *fixed* assign the exterior constant.

For the right derivative in (6), take $e=d+h$ and $t=d+\theta h$, $0<\theta<1$. In the limiting lattice translated back by $\theta h$, zero if present is free for both profiles. The right endpoint is free for $V_e$ and fixed for $V_d$. For the left derivative use the pair $d-h,d$ and $t=d-\theta h$. Zero if present is now fixed for both profiles. Again the right endpoint is free for the longer interval and fixed for the shorter one.

These limits follow first for any fixed number of terms of (5). Every shifted site except the two endpoints keeps its membership for all sufficiently small $h$. At the endpoints the signs are exactly those just given. Uniform tail bounds then give the traces, and bounded convergence justifies averaging in $\theta$.

In each case the slope is the product of the right endpoint's displacement from one when free and its residual $LV$ when fixed. These two factors correspond to the same left convention. In particular the two slopes agree off $\Gamma$. They are locally of bounded variation with purely atomic derivatives by the trace argument, so the distributional second derivative of $J$ is a locally finite signed sum of point masses. Its atom at $d$ equals $J'_+(d)-J'_-(d)$ since $J$ is locally Lipschitz and its almost-everywhere derivative has one-sided limits.

\newpage
# 4. Which combinations produce a corner?

Both one-sided slopes are strictly negative. To see this first average the optimal force at $d$ with the same force delayed by $h>0$. This is admissible at $d+h$ by (1). Writing $f=DV_d$ gives
$$
 J(d+h)\le J(d)-\tfrac14\|f-f(\cdot-h)\|_2^2.
$$
The compactly supported $f$ is nonzero by its first moment. Its derivative is purely atomic by Section 3, so there is at least one nonzero jump. On the interval of length $h$ just after this jump, the integral of the squared difference divided by $h$ tends to the squared jump. Thus $J'_+(d)<0$. The calculation below transfers strictness to the left derivative.

For $d\in\Gamma$, $d>0$, put
$$
 G_d=(L_{[0,d]})^{-1}\quad\text{on }\ell^2(\Gamma\cap[0,d]),\qquad
 r_d=\frac{G_d(0,d)}{G_d(0,0)} .
$$
For other $d>0$ put $r_d=0$. Here inverse entries are in the unit site basis. We obtain the exact slope ratio
$$
 \boxed{\quad\frac{J'_+(d)}{J'_-(d)}=\frac{1-r_d}{1+r_d}.\quad} \tag{7}
$$
In particular the normalized change of slope is
$$
 r_d=\frac{J'_-(d)-J'_+(d)}{J'_-(d)+J'_+(d)} ,
$$
and the corner points upward when $r_d>0$. A corner occurs exactly when $G_d(0,d)\ne0$ for a positive $d\in\Gamma$.

## Proof by eliminating the interior

Only $d\in\Gamma$ needs proof. Eliminate all strictly interior lattice sites by their equations. The two endpoint residuals then depend affinely on the two endpoint values, with matrix
$$
 S=\begin{pmatrix}a&b\\ b&a\end{pmatrix},\qquad a>|b|.
$$

\newpage

Indeed this is the Schur complement in the positive operator of (4), symmetric under reflection about the midpoint. All block inverses used here are bounded by (4). With endpoint values $(0,1)$, the residuals are $(h,-h)$ since reflection and subtraction from one preserve the profile. This uses $L1=0$ in the pointwise formula. The endpoint block of $G_d$ is $S^{-1}$, so $r_d=-b/a$.

For the left derivative the first site is fixed. Freeing the last then changes its value by $h/a$, giving $J'_-(d)=-h^2/a$. For the right derivative the first site is free. While the last is fixed, the first changes by $-h/a$, so the last residual is $-h(1+b/a)$. Its effective diagonal is $a-b^2/a$. Thus
$$
 J'_+(d)=-\frac{h^2(1+b/a)^2}{a-b^2/a}
         =-\frac{h^2}{a}\frac{a+b}{a-b}.
$$
Strict negativity of the right slope proves $h\ne0$ and gives (7).

## The remaining question

For irrational $A/B$ is $G_d(0,d)$ nonzero for **every** $d=mA+nB\ge2B-A$? Equivalently, does every one of those later deadlines give a corner? The indices $m,n$ may be negative. There is no ambiguity in their representation because $A/B$ is irrational.

Equation (3) includes entries of both signs. Connectivity of the two sites alone does not generally imply nonvanishing of an inverse entry. Sections 5 and 6 give sign arguments for shorter intervals. Section 7 constrains all later corners together. Section 8 settles two infinite families of later times.

\newpage

# 5. Before one extra long round trip

For $i\in\mathbb Z$ write
$$
 q_i=\lfloor iA/B\rfloor,\qquad x_i=iA-q_iB\in[0,B).
$$
View a lattice site $iA+jB$ as lying in column $i$. When $0<d<B$, each column has only the site $x_i$ if $x_i\le d$, and is empty otherwise. Consecutive occupied columns are connected by $-2$ if $q_{i+1}=q_i$, or $+1$ if $q_{i+1}=q_i+1$. There are no other off-diagonal couplings. These facts follow directly from (3).

For $d=mA+nB$ in this range, $d=x_m$ and $n=-q_m$. The two endpoint sites are connected exactly when
$$
 x_i<x_m\qquad\text{for every integer }i\text{ strictly between }0\text{ and }m.
 \tag{8}
$$
Thus the corner times are precisely the strict upper records of each of the two sequences $x_1,x_2,\ldots$ and $x_{-1},x_{-2},\ldots$. At these times the sign of $r_d$ is $(-1)^n$.

Here is the sign argument also needed below. On a tridiagonal chain with nonzero links, multiply successive coordinates by signs making all off-diagonal entries negative. For a positive operator bounded above and below as in (4), its inverse in these coordinates is strictly positive between connected sites. Indeed scale by a sufficiently large constant so that the Neumann series for the inverse has entrywise nonnegative terms. The term following a shortest path is positive. Undoing the signs gives one minus sign per positive link along the path. The number of increases of $q_i$ between the endpoint columns is $|n|$.

The two record sequences increase to $B$ by density of irrational rotations. Only finitely many records lie below any fixed bound less than $B$. Since $J''$ consists solely of atoms, $J$ is piecewise affine there. For instance $J(d)=2A-d$ up to $\min(A,B-A)$ by (2), since the four copies of the unknown correction are then disjoint and the optimal value of $V$ on $(0,d)$ is $1/2$.

\newpage

# 6. Dense jumps of both signs

For
$$
 B\le d<2B-A,\qquad d=mA+nB,
$$
we prove that $r_d$ is always nonzero. Its sign is $(-1)^n$ except when $n=1$ and $m\ge0$, in which case it is positive. In particular both signs occur densely on the open interval. Indeed each parity class of $n$ gives a dense set by irrational rotation modulo $2B$, and only finitely many exceptions lie in this interval.

## Eliminating runs of double columns

Put $e=d-B\in[0,B-A)$. Each column contains $x_i$, and contains $x_i+B$ as well exactly when $x_i\le e$. Call these columns double, the others single. A step from a double column to the next can never wrap modulo $B$, since $e+A<B$. Thus double columns form finite consecutive runs of uniformly bounded length. Each run begins immediately after a wrap and ends just before a step without a wrap.

For a run of length $k\ge1$ write $K_k$ for the $k$ by $k$ tridiagonal matrix with diagonal two and off-diagonals minus one. In each column order the lower site first. The diagonal block of the whole run and its two end couplings to the neighboring singles are
$$
 K_k\otimes H,\quad H=\begin{pmatrix}2&-1\\-1&2\end{pmatrix},\qquad
 l=\binom{1}{-2},\qquad r=\binom{-2}{1}.
$$
For the left coupling the preceding single is one vertical index above the new lower site, while for the right coupling the following single has the same vertical index as the last lower site. These are exactly the coefficients in (3).

Use $H^{-1}l=(0,-1)^t$, $H^{-1}r=(-1,0)^t$ and
$$
 K_k^{-1}(1,1)=K_k^{-1}(k,k)=\frac{k}{k+1},\qquad
 K_k^{-1}(1,k)=\frac1{k+1},
$$
as follows by linear interpolation with zero exterior data.

\newpage

Eliminating the run therefore subtracts $2k/(k+1)$ from both neighboring diagonals and gives a new link $+1/(k+1)$. There is no direct link between those neighbors before elimination. The result is a scalar tridiagonal operator $S$ on the singles. It is bounded above and below by (4) by the minimum characterization of the Schur complement. Between successive singles its link is positive exactly when $q_i$ increases by one between them. A run has exactly one wrap including its incoming and outgoing steps.

## Endpoints in distinct runs

Column zero starts a run. Column $m$ ends a run since $x_m=e$. The two runs have the same length $k=\lfloor e/A\rfloor+1$, by starting from zero or stepping backwards from $e$. Let $R=k$ be the first single after the first run, and $L=m-k$ the last single before the second.

A unit load at the lower site of column zero becomes a load of $1/(k+1)$ on single $R$ only. Indeed the product with the incoming link vanishes by the first entry of $H^{-1}l$, and the sign in eliminating a load is negative. Similarly a unit load at the upper site of column $m$ becomes $1/(k+1)$ on single $L$ only. When the runs are distinct, their eliminated inverse has zero cross term. Thus
$$
 G_d(0,d)=\frac{S^{-1}(R,L)}{(k+1)^2}.
$$
This remains true if the runs share a neighboring single. Since $q_R=0$ and $q_L=q_m-1=-n$, the tridiagonal sign argument gives the stated nonzero value's sign.

## Endpoints in one run

This occurs exactly when $d=B+mA$ with $m=k-1\ge0$. The direct inverse entry of the eliminated block is now $1/(3(k+1))$, so
$$
 G_d(0,d)=\frac1{3(k+1)}+\frac{S^{-1}(R,L)}{(k+1)^2}. \tag{9}
$$
Here $R$ and $L$ are neighboring singles linked across that run.

\newpage

## A strict bound on the return from a tail

We show that each one-sided tail beyond a single subtracts strictly less than two from its original diagonal four. Count all effects of a run on its own side, including the local diagonal reduction.

First take a finite chain ending at a single. If the reduction at the next single from farther sites is $t\le2$, a direct link $c=-2$ or $+1$ gives a reduction $c^2/(4-t)\le2$. For a run of length $j$ between the singles the reduction is
$$
 \frac{2j}{j+1}+
 \frac{1/(j+1)^2}{4-2j/(j+1)-t}
 \ \le\ \frac{2j}{j+1}+\frac1{2(j+1)}<2 .
$$
These formulas start with zero beyond the last single. They apply in either direction.

For infinite tails the same bounds hold by taking increasing finite truncations at singles. Indeed minimizing the quadratic form with a given value at the retained boundary site converges by density of finite sequences and boundedness of the form. In each direction there is a wrap at finite distance, because $0<A<B$ makes $q_i$ unbounded in both directions. At the corresponding run or direct positive link the bound is strict even for $t=2$. That strict inequality propagates back over finitely many links.

After eliminating both outside tails in (9), the two diagonal entries are therefore strictly larger than $4-2k/(k+1)-2=2/(k+1)$. The link is $1/(k+1)$. Inverting this two by two matrix gives
$$
 |S^{-1}(R,L)|<\frac{k+1}{3}.
$$
Equation (9) is positive, as required. This includes $d=B$.

At $d=2B-A$ the no-wrap property for steps leaving double columns fails. The sign rule itself can fail there, as the certified example in Section 9 shows. This does not decide whether later entries ever vanish.

\newpage
# 7. A sum rule for later times

The corner ratios satisfy
$$
 \prod_{d\in\Gamma,\ d>0}(1-r_d^2)=\frac14,\qquad
 \sum_{d\in\Gamma,\ d>R} r_d^2=
 \frac{A+B}{R}+O_{A,B}\!\left(\frac1{R^2}\right)
 \quad(R\to\infty). \tag{10}
$$
In particular there are corners arbitrarily far out. Even a gap starting at sufficiently large $R$ with no corners in its interior can have length at most $O_{A,B}(1)$.

## The diagonal entry

For real $D_0\ge0$ let
$$
 g(D_0)=\left(L_{[0,D_0]}^{-1}\right)(0,0)
 \quad\text{on the lattice }\Gamma .
$$
It starts at $1/4$ and is nondecreasing, since $1/g$ is the minimum of $\|Du\|_{\ell^2}^2$ over sequences supported on the strip with $u(0)=1$. This variational formula follows by eliminating the other sites. The term at zero in $Du$ equals one, so $g\le1$.

By the uniformly convergent series of Section 3 the function is right continuous. At every $d>0$ its left limit corresponds to excluding the site $d$, if present. There is no change at other times. In the notation of Section 4, excluding $d$ gives $1/a$, while including it gives $a/(a^2-b^2)$. Thus
$$
 g(d-)=g(d)(1-r_d^2).
$$
The derivative measure of $g$ is purely atomic by Section 3. The same is true of $\log g$, since the logarithm is Lipschitz on $[1/4,1]$ and $g$ is increasing. Consequently for any $R>0$
$$
 \sum_{0<d\le R}-\log(1-r_d^2)=\log(4g(R)). \tag{11}
$$
Here and in subsequent sums only $d\in\Gamma$ is needed.

\newpage

## Estimating the tail by a trial sequence

We prove
$$
 \frac1{g(R)}=1+\frac{A+B}{R}+O_{A,B}\!\left(\frac1{R^2}\right).
 \tag{12}
$$
Identify $u$ with a sequence on pairs $(i,j)$ using time $iA+jB$. Write $f=Du$ for its mixed backward difference. All row and column sums of $f$ vanish by telescoping, since the support of each row and column is finite. On the axis $j=0$ we have $f(0,0)=1$ and there are at most $(R+A+B)/A$ further positions with nonzero entries. The axis $i=0$ has at most $(R+A+B)/B$. These further positions are disjoint. By Cauchy–Schwarz,
$$
 \|f\|_2^2\ge 1+(A+B)/(R+A+B).
$$

For the upper bound it suffices to construct a finite array $f$ supported in the time interval $[0,R]$, with $f(0,0)=1$ and all row and column sums zero. Indeed its two cumulative sums give a preimage supported in $[0,R]$ by the argument in Section 8, with value one at zero.

Put $N=\lfloor R/A\rfloor$, $M=\lfloor R/B\rfloor$ and use point masses denoted by $\delta$. First take
$$
 f_{\rm axes}=\delta_0\otimes\delta_0
 -\frac1N\sum_{i=1}^N\delta_i\otimes\delta_0
 -\frac1M\sum_{j=1}^M\delta_0\otimes\delta_j.
$$
This array has squared norm $1+1/N+1/M$. It remains to supply positive row sums $1/N$ for the listed positive rows, and column sums $1/M$ for the listed positive columns, using entries off the axes.

For all sufficiently large $R$, let $X,Y$ be uniform probability vectors on the row and column indices whose respective times $iA,jB$ lie in $[R/3,5R/12]$. For each listed $i$, let $P_i$ be uniform on the columns with times in $[R/8,R/4]$ if $iA\le R/2$, or in $[-R/4,-R/8]$ otherwise. Define $Q_j$ on rows by the analogous rule for each listed $j$.

\newpage

Use the correction
$$
 f_{\rm off}=\frac1N\sum_{i=1}^N(\delta_i-X)\otimes P_i
 +\frac1M\sum_{j=1}^M Q_j\otimes(\delta_j-Y)
 +X\otimes Y.
$$
Its row sums are the required uniform vector on $1,\ldots,N$, since the first sum gives that vector minus $X$, the second gives zero, and the last term gives $X$. Column sums follow by symmetry.

Each term lies within the permitted strip. In fact a positive time up to $R/2$ can be paired with any time in $[R/8,R/4]$, and a time between $R/2$ and $R$ can be paired with any time in $[-R/4,-R/8]$. Times in $[R/3,5R/12]$ can be paired with either of these groups or each other. None of these entries lies on the axes.

All the uniform probability vectors have entries $O_{A,B}(1/R)$. Consequently $f_{\rm off}$ has entries of size $O_{A,B}(R^{-2})$, on $O_{A,B}(R^2)$ positions. Its squared norm is $O_{A,B}(R^{-2})$. Adding the two disjoint parts proves (12).


## From logarithms to squares

Now $g(R)\to1$, so (11) gives the product in (10), with absolute convergence of the logarithms. The tail of the logarithmic sum is $\log(1/g(R))=(A+B)/R+O_{A,B}(R^{-2})$. For $x\ge0$ one has $0\le x-(1-e^{-x})\le x^2/2$. Thus passing from $-\log(1-r_d^2)$ to $r_d^2$ changes the tail by at most half the square of its logarithmic sum. This proves (10).

Finally compare the two tails at $R$ and $R+C$. For sufficiently large fixed $C$ depending on $A,B$, the decrease of the main term exceeds the sum of the two error bounds. Hence the interval contains a corner, up to the choice of including its upper endpoint.

\newpage

# 8. Two families of late corners

For $d=mA+nB\ge B$ with $m=-1$ or $n=-1$, we have $r_d<0$. In particular the subfamily $mA-B\ge B$ already gives a sequence of corners spaced by $A$. We use an electrical network interpretation of the inverse entry.

## From mixed differences to currents

Take a bipartite graph with row vertices $R_i$ and column vertices $C_j$, $i,j\in\mathbb Z$. Include an edge from $R_i$ to $C_j$ whenever
$$
 0\le iA+jB\le T=d+A+B.
$$
The direction is a sign convention. Give each edge conductance one. Write $E_0=(0,0)$ and $E_1=(m+1,n+1)$ for the two extreme edges, using pairs of indices as labels.

The operator $D$ on sequences supported in $[0,d]$ maps onto the closed space of square-summable edge currents with zero divergence. Indeed each row and column sum vanishes by telescoping. Conversely, given such a current, extend it by zero to all pairs and take cumulative sums in the $i$ coordinate from $-\infty$. This gives a square-summable array supported in $[0,T-A]$ by the zero column sums and uniformly bounded lengths of the columns. Its row sums are constant in $i$ because their first differences are zero. They form a square-summable sequence by bounded row lengths, so this constant is zero. Taking cumulative sums in $j$ now gives the desired preimage on $[0,d]$.

Consequently the orthogonal projection onto the divergence-free space is $P=D G_d D^*$, with $D$ here restricted to that strip and $D^*$ its adjoint. The values of $Du$ on the two extreme edges equal $u(0)$ and $u(d)$, so
$$
 P(E_0,E_1)=G_d(0,d).
$$
The complementary projection is onto the closure of potential differences, by the adjoint relation between divergence and differences.

\newpage

## A sign when the two edges share a vertex

Apply $I-P$ to the unit current on $E_0$. This gives the voltage differences on all edges for unit injection at $R_0$ and extraction at $C_0$. We justify the maximum principle here without imposing a condition at infinity.

Exhaust the graph by finite induced subgraphs containing $E_0$. On each take the corresponding complementary projection and extend it by zero on omitted edges. These currents have norms at most one. Any weak limit has the prescribed divergence since each vertex has finite degree. It also has zero circulation around every finite cycle since the finite currents are potential differences.

To see uniqueness of such a limit in this graph, every column of $D$ for a unit input is a finite four-edge cycle. Thus zero circulation makes the limit orthogonal to the entire image of $D$ by density, and the divergence condition fixes the complementary projection. This proves convergence on every fixed edge.

In the finite component of $E_0$ normalize the sink potential to zero. By the maximum principle the source potential $M$ is largest and zero is smallest. Moreover $M\ge1/\deg(R_0)$ by summing the outgoing currents. If a fixed path runs from the sink to a vertex without visiting the source, then $M$ minus the potential there is bounded below by $M$ times the product of the reciprocal degrees along the path after the sink. This follows by averaging the nonnegative deficits at each interior vertex. The reflected assertion holds for paths from the source avoiding the sink. All bounds persist in the exhaustion.

For $m=-1$, the second edge shares the source. A path from $C_0$ avoiding it is
$$
 C_0,\ R_1,\ C_n,\ R_{-1},\ C_{n+1}.
$$
Each listed edge is present since $T=(n+1)B$ and $nB-A=d\ge B$. For $n=-1$ the second edge shares the sink. Choose an integer $k$ with $B\le kA\le (m+1)A-B$, possible since $mA-B\ge B$. Use
$$
 R_0,\ C_1,\ R_k,\ C_{-1},\ R_{m+1}.
$$
In both cases the oriented voltage difference on $E_1$ is strictly positive. Hence $P(E_1,E_0)<0$, proving the assertion.

\newpage
# 9. Checking individual late corners

An input $d=mA+nB>0$ determines a countable strip. Even when it is infinite, a finite certificate can establish a nonzero $G_d(0,d)$. Approximate $L_{[0,d]}^{-1}\mathbf e_0$ by a finitely supported vector $v$ on the strip. Here $\mathbf e_0$ is the unit load at site zero. Compute
$$
 \varepsilon=(N_A N_B)^2\sum_x |(L_{[0,d]}v)(x)-\mathbf e_0(x)|.
$$
Use (4) with $R=d$. Each entry of the true inverse column differs from the corresponding entry of $v$ by at most $\varepsilon$, by the inverse norm bound and $\|\cdot\|_2\le\|\cdot\|_1$. It suffices to visit the listed sites, their stencil neighbors and zero. In particular the residual includes contributions just outside any computational truncation but inside the true strip.

For example take $A=(\sqrt5-1)/2$, $B=1$. The following ratios are certified to round to the displayed numbers.
$$
\begin{array}{rr|r}
 m&n&r_{mA+nB}\\\hline
 -1&1&-0.2500000000\\
 1&0&0.5333333333\\
 0&1&0.3442889205\\
 5&-2&0.0146712382\\
 -3&3&-0.0027622054\\
 -1&2&-0.2088435821\\
 3&0&0.1936089698\\
 8&-3&0.0014224659\\
 13&-5&-0.0006715543
\end{array}
$$
In particular at $d=2B-A$ the jump is negative despite even $n$. The earlier sign rule cannot simply be continued beyond its stated range.

The accompanying checker uses integer comparisons of quadratic irrationals to test strip membership and rational arithmetic for the residual and ratio bounds. The numerical procedure used to find trial vectors is immaterial to acceptance. A small residual alone cannot certify that a true entry vanishes.

\newpage
\newpage

# 10. Which corners dominate at long deadlines?

In fact the two families in Section 8 account for the **entire leading tail** in (10). Uniformly for $d=mA+nB\to\infty$, with $T=d+A+B$,
$$
 r_d=
 \begin{cases}
 -B/T+O(T^{-2}), &m=-1,\\
 -A/T+O(T^{-2}), &n=-1,\\
 O(T^{-2}), &m,n\ne-1.
 \end{cases}
$$
Constants may depend on $A,B$. In particular
$$
 \sum_{\substack{d=mA+nB>R\\m,n\ne-1}} r_d^2=O(R^{-2}).
$$
Indeed the two families have $T$ running in steps $B$ and $A$ respectively. Summing their squared asymptotics by integral comparison gives $(A+B)/R+O(R^{-2})$, so the sum assertion follows from (10).

Use the graph of Section 8. Put $f=P\mathbf e_{E_0}/g(d)$, the least squared norm divergence-free current with $f_{00}=1$. Thus $f_{m+1,n+1}=r_d$. On the other edges incident to $R_0$ the mean is $-1/\lfloor T/B\rfloor$, and on those incident to $C_0$ it is $-1/\lfloor T/A\rfloor$. Subtracting the squared cost of these two means and of $f_{00}$ from (12) leaves $O(T^{-2})$. Hence the individual axis entries apart from the origin are $O(T^{-1})$, and
$$
 \sum_{i\ne0,\ j\ne0}|f_{ij}|^2=O(T^{-2}).
$$

On every edge apart from $E_0$ write $f_{ij}=p_i-q_j$. Such potentials exist because every finite cycle away from $E_0$ pairs to zero with $f$ by minimality. Integrate along finite paths in each component. We will only compare rows with common neighbors or columns with common neighbors.

\newpage

## From mean square to pointwise estimates

Take nonzero rows in an interval of length $T/2$ in the coordinate $iA$. Call this set $I$ and write $\bar p_I$ for its mean potential. There are at least $cT$ common nonzero column neighbors for large $T$, with $c>0$ depending only on the two periods. Summing over these columns and using that a mean minimizes squared deviations yields
$$
 \sum_{k\in I}|p_k-\bar p_I|^2=O(T^{-3}).
$$
Now center the interval at a particular nonzero row $i$. For each of its nonzero column neighbors $j$, at least $c'T$ rows $k$ in $I$ also meet $j$. Average
$$
 f_{ij}=p_i-\bar p_I+(\bar p_I-p_k)+f_{kj}
$$
over these rows. The mean of the parenthesized term is $O(T^{-2})$ by the deviation bound. The sum over $j$ of the absolute values of the averages of $f_{kj}$ is $O(T^{-1})$. Indeed each is at most $C/T$ times the sum of $|f_{kj}|$ over those rows, and the combined sum of absolute values over $O(T^2)$ pairs is $O(1)$ by Cauchy–Schwarz. The sum of $f_{ij}$ over nonzero neighbors is $O(T^{-1})$ by zero divergence and the axis estimate. There are order $T$ neighbors, giving
$$
 |p_i-\bar p_I|=O(T^{-2}).
$$

Intervals centered at two such rows at distance at most $T/4$ overlap in at least $c''T$ rows. Averaging the deviation estimates over their overlap bounds the difference of means by $O(T^{-2})$. A bounded number of these steps connects any two nonzero rows at distance at most $T$, skipping zero. The same conclusion holds for columns.

Thus along any nonzero row all entries away from the axes differ by $O(T^{-2})$, and their mean is $O(T^{-2})$ by zero divergence. Along an axis the entries apart from the origin also differ by $O(T^{-2})$, by comparing two columns or rows. The two axis means above now give the stated formulas.
\newpage

# 11. The limiting profile of late jumps

We can resolve a whole quadrant of the remaining sign problem at sufficiently large times. For fixed $A,B$ and $m,n\ge0$, every sufficiently large $d=mA+nB$ has $r_d>0$. In particular the gaps between successive corners from this quadrant tend to zero. Indeed a finite initial segment of the residues of $mA$ modulo $B$ forms an arbitrarily fine net. For late times the required shifts by $nB$ are nonnegative.

More generally suppose $m,n\ne-1$. Set $x=(m+1)A/T$. Uniformly for $x$ in any bounded interval and $T\to\infty$,
$$
 \frac{T^2}{AB}r_d=2\chi(x)+W(x)+o(1),\qquad
 \chi=\mathbf1_{(0,1)}, \tag{13}
$$
where $W$ is continuous, tends to zero at both infinities, and equals
$$
 W(x)=\frac4\pi\int_0^\infty
 \cos((2x-1)z)\,\frac{s(z)^2(s(z)-\cos z)}{1-s(z)^2}\,dz,
 \qquad s(z)=\frac{\sin z}{z}. \tag{14}
$$
The quotient is interpreted by continuity at zero. In (13) $x$ can approach either endpoint from either side. The two excluded axes are exactly $x=0,1$.

## Extracting scaled potentials

Use $f,p_i,q_j$ from Section 10. The letters $P_i,Q_j$ below denote scaled potentials, independent of the trial probabilities of Section 7. Write
$$
 x_i=iA/T,\quad y_j=jB/T,\qquad
 P_i=\frac{T^2}{AB}p_i,\qquad Q_j=-\frac{T^2}{AB}q_j
$$
with $i,j\ne0$. Shift the potentials by opposite constants after scaling so that $P_1=0$. By Section 10 each family has bounded differences between any two sites within scaled distance one. Both families are locally uniformly bounded, since $P_1+Q_1$ is bounded on the edge $(1,1)$ for large $T$.

\newpage

## From the row equations to integrals

On summing the free entries of row $i\ne0$ and using its axial entry when present, we obtain on any bounded range
$$
 P_i+\frac BT\sum_{\substack{j\ne0\\0\le x_i+y_j\le1}}Q_j
   =\chi(x_i)+O(1/T).
$$
Indeed the number of terms is $T/B+O(1)$, and $f_{i0}=-A/T+O(T^{-2})$ when present. Similarly,
$$
 Q_j+\frac AT\sum_{\substack{i\ne0\\0\le x_i+y_j\le1}}P_i
   =\chi(y_j)+O(1/T).
$$
No nonzero grid point under consideration equals one, since $T=(m+1)A+(n+1)B$ and neither coefficient vanishes.

Consequently the adjusted values $P_i-\chi(x_i)$ and $Q_j-\chi(y_j)$ differ at any pair of their own sites on a given compact set by at most $C(|x_i-x_k|+1/T)$ or its column counterpart. To see this, bound the change of the sums by the number of entering and leaving terms times a local bound on each summand. Linearly interpolate these adjusted values, skipping zero. The smallest spacing is of order $1/T$, so the interpolants are locally uniformly Lipschitz.

Passing along any sequence to a locally uniformly converging subsequence and adding back $\chi$ defines limiting functions $P,Q$ with continuous adjusted versions. Passing to the limit in the sums is valid by uniform convergence of the adjusted functions and ordinary Riemann sums for the two jumps. At all arguments away from zero and one,
$$
 P+KQ=\chi,\qquad Q+KP=\chi,\qquad
 (Kv)(x)=\int_0^1 v(t-x)\,dt. \tag{15}
$$
The identities for the adjusted functions extend across both jumps.

\newpage

## Removing ambiguity in the limit

The local difference bounds on the potentials pass to the limit. In particular $Q(-x)-Q(1-x)$ is essentially bounded on the whole line, by connecting points with two steps of length less than one. Thus $KQ$ is globally Lipschitz by its derivative formula. The same holds for $KP$.

The squared estimate of Section 10 gives
$$
 \int_{\mathbb R}\int_0^1 |P(x)+Q(t-x)|^2\,dt\,dx<\infty. \tag{16}
$$
Indeed on a bounded part of the strip $0\le x+y\le1$ use Riemann sums of mesh area $AB/T^2$. After substitution of the scaled potentials these sums, omitting the axes, are at most $T^2/(AB)$ times the total squared norm off the axes. This bound is uniform as the bounded part increases. The omitted lines have measure zero.

Set $H(x)=P(x)+Q(1-x)$. Then $H-2\chi$ has a continuous representative and $H(x)\to0$ as $|x|\to\infty$. Otherwise along a sequence escaping to infinity the integrand in (16) stays bounded below on disjoint rectangles of fixed positive area next to $t=1$, by the uniform Lipschitz estimates away from the jumps.

Let $b(x)=(1-|x|)_+$. We have $K^2v=b*v$ and $K\chi=b$. Eliminate one function at a time in (15) and reflect the second result to get
$$
 H-b*H=2\chi-b(x)-b(1-x). \tag{17}
$$
There is at most one such solution with continuous adjustment and decay. The difference of two solutions is a continuous function tending to zero at infinity and equal to its own average under $b$. If nonzero, it or its negative has a positive maximum. Positivity of $b$ on $(-1,1)$ propagates the same maximum to the entire line, a contradiction.

\newpage

## Fourier evaluation and the sign

For real frequency $k$ write $z=k/2$. The transforms of $\chi$ and $b$ are $e^{-iz}s(z)$ and $s(z)^2$. Subtract $2\chi$ from the proposed solution of (17). The remaining equation has right side $2b*\chi-b(x)-b(1-x)$. Its transform is
$$
 2e^{-iz}s(z)^2(s(z)-\cos z).
$$
Dividing by $1-s(z)^2$ gives an integrable function of $k$, bounded at zero by Taylor expansion and $O(k^{-2})$ at infinity. Its inverse transform is (14). This function is continuous and decays, and satisfies the required equation by Fourier inversion. Thus $H=2\chi+W$ away from the two jumps. Use this version everywhere, with the indicator excluding its endpoints.

For the actual endpoint edge the scaled current equals $P_{m+1}+Q_{n+1}$ and $y_{n+1}=1-x_{m+1}$. Its adjusted value therefore converges to $W(x)$ along all convergent subsequences of the scaled positions, using the adjusted interpolants even at the jumps. Uniqueness of $W$ and compactness prove the local uniform assertion in (13).

To see the sign, set $W_0=2b*\chi-b(x)-b(1-x)$. Then $W=W_0+b*W$. The function $W_0$ is symmetric about $1/2$ and has integral zero. It equals $2x(1-x)$ on $[0,1]$, $x(1+x)$ on $[-1,0]$ and vanishes outside $[-1,2]$ with the corresponding reflected expression on $[1,2]$. Thus all its positive mass lies closer to $1/2$ than its negative mass.

\newpage

## Positivity on the central interval

On $0\le x\le1$ every convolution $b^{*j}*W_0$ for $j\ge1$ is nonnegative. To prove it put $v=x-1/2$. After pairing the two sides of $W_0$, the weight at distance $t\ge0$ from $1/2$ is
$$
 b^{*j}(t-v)+b^{*j}(t+v).
$$
For $j=1$ this even function of $t$ is nonincreasing on $t\ge0$. It is constant up to $|v|$ since $|v|\le1/2$, then decreases until it vanishes. For higher powers convolve this same even function with further copies of $b$. Convolution preserves the property, as follows by writing the factors as integrals of centered interval indicators. The weight thus favors the positive part of $W_0$. For $j=1$ the integral is strictly positive, since the weight decreases on part of the negative region.

Iterate $W=W_0+b*W$. The remainder $b^{*N}*W$ tends uniformly to zero. Indeed $W$ tends to zero at infinity, while $\|b^{*N}\|_\infty\to0$ by Fourier inversion and dominated convergence applied to $s(k/2)^{2N}$. It follows that $W>0$ throughout $[0,1]$ and $H>2$ on the open interval. This and (13) prove the asserted positive sign, including sequences approaching either end from inside.

## Sign changes outside

The function $W$ takes both signs arbitrarily far to the right. Put $a(x)=(1-|x|)_+^3/6$. Distributionally $a''=b-\delta_0$. Therefore $(a*W)''=-W_0$ and $a*W$ is affine for $x>2$. Decay forces it to vanish there. If $W$ eventually has one weak sign then positivity of $a$ on $(-1,1)$ makes $W$ identically zero on a right half-line.

\newpage

That last possibility is impossible. For $x>2$ we have $W=b*W$ and
$$
 W''(x)=W(x+1)-2W(x)+W(x-1).
$$
Vanishing on $x>M$ for $M\ge2$ forces vanishing on $x>M-1$. Repeating and using the equation for $x>2$ gives vanishing for $x>1$. In that case $b*W=O((2-x)^2)$ as $x\uparrow2$, whereas $W_0$ has a simple zero there. This contradicts $W=W_0+b*W$.

## Late windows contain both signs

Take a bounded open interval $I$ on which $H$ is continuous and strictly of one sign, avoiding zero and one. Either sign is available by the preceding arguments. Fix $h>0$. For all sufficiently large $R$ there are at least $c_h R$ distinct corners of that sign in $R<d<R+h$, for some $c_h>0$ depending also on the periods and $I$.

Indeed restrict $(m+1)A/R$ to a closed subinterval of positive length inside $I$. This gives order $R$ consecutive choices for $m$. In every block of a fixed sufficiently large number of consecutive indices the residues of $mA$ modulo $B$ meet the reduction of $(R,R+h)$, by density and translation of a fixed finite net. For each such hit choose $n$ giving a time in the window. Then $(m+1)A/T$ differs from $(m+1)A/R$ by $O(1/R)$ uniformly here. Formula (13) gives the desired sign for all these choices, whose times are distinct by irrationality.

This shows how a curve with a smooth leading decay can have numerous slope changes in either direction. It leaves open the possibility of individual cancellations outside the regions covered by the sign arguments.

\newpage

# 12. Summing the scaled profile

For the two axes the first-order asymptotics are in Section 10. For all other indices we have the uniform bound
$$
 |r_d|\le C T^{-2}e^{-c|x|},\qquad
 x=(m+1)A/T,\quad T=d+A+B,\qquad m,n\ne-1 \tag{18}
$$
for sufficiently large $T$, with $C,c>0$ depending on the periods.

## Decay along a strip

Use the currents and potentials of Section 10. For $t\ge2T$ let $E(t)$ be the sum of $f_{ij}^2$ over edges with $iA\ge t$. We claim
$$
 E(t+T)\le C[E(t)-E(t+T)]. \tag{19}
$$
To see this, use the potential with values
$$
 (p_i-p_*)\mathbf1_{iA\ge t}\quad\text{on rows},\qquad
 (q_j-p_*)\mathbf1_{-jB\ge t}\quad\text{on columns},
$$
where $p_*$ is the average on rows $t\le iA<t+T$. Its edge differences are square summable, since they equal $f$ on the far side, vanish on the near side and have only finitely many crossing edges. These differences are orthogonal to $f$. Indeed they pair to zero with every finite four-edge cycle from Section 8, so by density with the image of $D$.

On every edge $0\le iA-(-jB)\le T$. If $-jB\ge t$, the contribution to the pairing is $f_{ij}^2$. This includes every edge with $iA\ge t+T$. The remaining nonzero terms are $f_{ij}(p_i-p_*)$ with $t\le iA<t+T$.

\newpage

Write $E_*=E(t)-E(t+T)$. The comparison by common columns of Section 10 gives
$$
 \sum_{t\le iA<t+T}|p_i-p_*|^2\le C E_*/T .
$$
In detail, split the band into three overlapping intervals of length $T/2$ with consecutive starts $T/4$ apart, taking them half open. In each interval compare all rows over at least $cT$ common columns. The sum of squared deviations from the interval mean is at most $C E_*/T$. On the overlaps of at least $c'T$ rows this bounds squared differences of the means by $C E_*/T^2$. Combining gives the displayed estimate.

Since each row has $O(T)$ edges, Cauchy–Schwarz bounds the crossing terms by $C E_*$. This proves (19), a geometric contraction at steps $T$. Starting at $t=2T$ with $E(2T)=O(T^{-2})$ and interchanging rows and columns gives exponential decay toward either end of the strip.

## From the local energy to a single edge

For an edge with $iA\ge5T$, all rows and columns used in the pointwise estimates of Section 10 can be restricted to the part with row times at least $iA-3T$. Indeed to compare the columns adjacent to row $i$, the column intervals centered on them extend their range by at most $T/4$ on each side. Any row meeting these columns has time at least $iA-2T$. The means on those columns are estimated by the same row argument with the roles exchanged. No axis edge is involved. In that argument a bound $E_{\rm loc}$ for the local squared sum in place of $O(T^{-2})$ gives a bound $C\sqrt{E_{\rm loc}}/T$ on individual entries. This follows by homogeneity of the mean and overlap estimates, using the exact zero row and column sums in this region.

Taking $E_{\rm loc}=E(iA-3T)$ gives (18) for large positive $x$. Large negative $x$ corresponds to a large positive column time $(1-x)T$ and follows by symmetry. The remaining bounded range follows from Section 10.

\newpage

## Total squared jumps away from the axes

In fact
$$
 \sum_{\substack{d=mA+nB>R\\m,n\ne-1}}r_d^2
 \ \sim\ \frac{AB}{2R^2}\int_{\mathbb R}H(x)^2\,dx. \tag{20}
$$
For the proof use the plane coordinates $u=(m+1)A$, $v=(n+1)B$ and $T=u+v$, $x=u/T$. The area element is $T\,dT\,dx$ and the lattice cell area is $AB$. Restrict first to $R<d\le \lambda R$ and $|x|\le M$, with fixed $\lambda>1$, $M>1$. In the coordinates $(u/R,v/R)$ these are ordinary Riemann sums over a bounded region. The shifts of the two time boundaries by $(A+B)/R$ vanish in these coordinates. Omitting the axes does not affect the integrals.

By (13) one may replace $r_d$ by $AB H(x)/T^2$ in the sums on this region with uniform error $o(R^{-2})$ per entry. The resulting limits, with $M$ then sent to infinity, are
$$
\begin{aligned}
 \lim_{R\to\infty} R^2\!\!\sum_{\substack{R<d\le\lambda R\\m,n\ne-1}} r_d^2
 &=\frac{AB}2(1-\lambda^{-2})\int H^2,\\
 \lim_{R\to\infty}\ \sum_{\substack{R<d\le\lambda R\\m,n\ne-1}} r_d
 &=\log\lambda\int H .
\end{aligned} \tag{21}
$$
The absolute sums have the corresponding limit with $|H|$. To justify the tails, the number of sites in $S<T\le2S$ and $k\le |x|<k+1$ is at most $C(k+1)S^2$ for $S\ge1$ by counting the possible $u$ and then $v$ values. Use (18) and sum over $k$. The bound also gives exponential decay of $H$ away from its jumps by (13), choosing lattice points approaching any prescribed scaled position. Summing the squared bound over dyadic shells gives (20) by dominated convergence.

\newpage

## Both slopes have the same leading asymptotic

The integral of $H$ is four. Indeed $2\chi$ contributes two, and by (14) the transform of $W$ at zero equals
$$
 \lim_{z\to0} \frac{2s(z)^2(s(z)-\cos z)}{1-s(z)^2}=2 .
$$
Here $W$ is integrable by the exponential estimate. The two axis families each contribute $-\log\lambda+o(1)$ to the signed sum of $r_d$ on $R<d\le\lambda R$, by Section 10. By (21) the signed sum over all sites is therefore $2\log\lambda+o(1)$.

Put $S(d)=-J'_+(d)$. On each compact interval in $(0,\infty)$ this function is bounded away from zero. Both one-sided limits are positive at each point by Section 4, so this follows by a finite covering. Its logarithm is of bounded variation with only jumps, by the bounded variation result in Section 3 and the Lipschitz bound on the logarithm there. Consequently (7) gives
$$
 \log\frac{S(\lambda R)}{S(R)}
 =\sum_{R<d\le\lambda R}\log\frac{1-r_d}{1+r_d}
 =-4\log\lambda+o(1).
$$
The Taylor error is bounded by a constant times the sum of squares by (10). Moreover $S(tR)/S(R)$ stays bounded on $1\le t\le\lambda$ uniformly as $R\to\infty$, using the absolute sums on this shell and the axis estimates.

It follows by bounded convergence that
$$
 \frac{J(R)-J(\lambda R)}{R S(R)}
 \ \longrightarrow\ \int_1^\lambda t^{-4}\,dt=\frac{1-\lambda^{-3}}3 .
$$
Comparing with $J(R)\sim12(AB)^2/R^3$ in Section 2 and using (7) again yields
$$
 J'_\pm(d)\sim -36(AB)^2/d^4.
$$
Thus the jumps occur around a common asymptotic rate of decrease even though neither their signs nor their relative sizes are uniform.

\newpage
# 13. What the asymptotics leave open

\begin{center}
\includegraphics[width=.97\linewidth]{profile.pdf}
\end{center}

The two plots show the profile $H=2\chi+W$ against $x=(m+1)A/T$. The left plot omits the two axis families. The right plot enlarges part of the region beyond one. It uses a numerical convolution on a finite periodic grid as described in the accompanying materials. The proof of the sign changes uses (17).

A compact interval that stays clear of zeros of $H$ and of its two jumps gives a sign for all sufficiently late combinations whose scaled positions stay in that interval. This test has a limitation. For positions approaching a zero or escaping to infinity the limiting value of the scaled jump can be zero. It need not follow that the jump of a particular finite system vanishes. The question in Section 4 asks for an exact nonvanishing result or an exact cancellation.

## Related problems

Avdonin and Tucsnak [1] studied simultaneous control of two strings with different lengths, driven by a common prescribed displacement. Their Theorems 1.2 and 1.4 connect spectral reachability to irrational lengths and a sharp time threshold. Here the rods are free and the force must translate their two constant modes while cancelling all nonconstant modes.

Gugat, Trélat and Zuazua [2] studied optimal Neumann control of one wave equation with a fixed opposite end. Kostin and Gavrikov [3] considered longitudinal motion of an elastic rod with distributed forces and end loads, minimizing mean mechanical energy. The present question concerns changes of the least integrated squared common force as the available time varies.

\newpage

# References and checks

1. S. Avdonin and M. Tucsnak, *Simultaneous controllability in sharp time for two elastic strings*, ESAIM Control, Optimisation and Calculus of Variations **6** (2001), 259–273. [Journal](https://doi.org/10.1051/cocv:2001110) and [text](https://www.numdam.org/item/COCV_2001__6__259_0.pdf).

2. M. Gugat, E. Trélat and E. Zuazua, *Optimal Neumann control for the 1D wave equation: Finite horizon, infinite horizon, boundary tracking terms and the turnpike property*, Systems & Control Letters (2016). [Journal](https://doi.org/10.1016/j.sysconle.2016.02.001) and [preprint](https://arxiv.org/abs/1505.05017).

3. G. Kostin and A. Gavrikov, *Optimal Control of Longitudinal Motions for an Elastic Rod with Distributed Forces*. [Chapter](https://doi.org/10.1007/978-3-031-80103-7_9) and [2022 preprint](https://arxiv.org/abs/2206.06139).

## Independent checks

The exact certificate computation of Section 9 uses finite residuals for infinite operators. The checker is in verify.py. It also rejects four altered records.

Two additional calculations use different formulations. One computes currents in a finite bipartite graph by a grounded Laplacian. The other minimizes a vector of binned forces subject to the two sets of folded sums and the prescribed moment. Only the residual calculation gives a rigorous infinite-strip enclosure.

The limiting profile was evaluated both from the Fourier integral and by a periodic convolution calculation. These numerical comparisons supplement the proof and are not needed for the analytic results.
