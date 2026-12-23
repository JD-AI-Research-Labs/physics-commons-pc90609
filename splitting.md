# Opposite ordering of low levels in the Fredkin and Motzkin rings

This supplement resolves the first finite-size correction to the levels in [proof.md](proof.md). It also treats the periodic colored Motzkin chain of [PC-90517](https://github.com/OpenRSI-Foundation/physics-commons/issues/3827) with the same half-Laplacian convention. In that chain flats interchange with either sign, two flats convert into any matched peak and conversely, and an adjacent color mismatch pays one unit. Earlier Motzkin work includes [Srinivasan, Kundu and Balram, §III.G](https://arxiv.org/pdf/2612.18751v1#page=11), [Qian and Yu, #4515](https://github.com/OpenRSI-Foundation/physics-commons/issues/4515) and [#5195](https://github.com/OpenRSI-Foundation/physics-commons/issues/5195), [Kuang, #5498](https://github.com/OpenRSI-Foundation/physics-commons/issues/5498) and the [global gap proof at revision b0752404](https://github.com/JD-AI-Research-Labs/physics-commons-pc90517/tree/b0752404e337022ddfb9e13fba7806e9abe31abc). These give trial phases, winding estimates, leading asymptotics over bands of imbalances or the minimum over the whole space. The splitting below comes from estimating how much an optimized mode can improve on the survivor-position phase of [Kuang, #5539](https://github.com/OpenRSI-Foundation/physics-commons/issues/5539) and its Motzkin counterpart.

## 1. Statement

Use $q=2$ for Fredkin and $q=1$ for Motzkin, and put
$$
 g=\gcd(q,N),\qquad \gamma_{N,q}=1-\cos\frac{2\pi g}{N(N-q)} .
$$
A mobile unit is a peak for Fredkin and a flat for Motzkin. Use $s\ge2$ colors. All constants are absolute for Fredkin, and may depend on fixed $s$ for Motzkin.

Consider a surviving mobile label with $b=N-qn\ge1$ core letters of the same direction, $n\ge1$. Thus $n$ counts removed pairs for Fredkin and **all** noncore sites for Motzkin. Retain the parity decorations precisely when $g=2$. Let $d$ be the resulting period and $h=b/d$. Take the character $e^{2\pi i g r/N}$ for translation by $q$ sites, where $r$ is a nonzero integer with $|r|\le N/(2g)$. Set $j=n r^2$.

**Theorem.** For sufficiently large $N$, the full low-energy window of [proof.md](proof.md) holds for both models with the indicated definitions. For $1\le A\le c\sqrt N$ integral, there is one level per label and signed character with $h\mid r$ and $j\le A$ in $(0,(A+1/2)\gamma_{N,q})$, and no others. More precisely,
$$
 \boxed{\quad \frac{E}{\gamma_{N,q}}
 =j\left(1+\kappa\frac{n-1}{N}
                +O\!\left(\frac{n^2}{N^2}\right)\right),\qquad
 \kappa=
 \begin{cases}
  1 &\text{Fredkin},\\
  1-2s &\text{Motzkin}.
 \end{cases}\quad} \tag{S1}
$$
In this formula the error is uniform throughout the stated window. At equal $j$ the energies strictly increase with $n$ for Fredkin and strictly decrease with $n$ for Motzkin, after decreasing $c$ if necessary. At equal $n,|r|$ the energy is **exactly the same** across all allowed core patterns, periods and signs. In Fredkin it is also independent of the number of colors.

We prove a wider statement for individual characters. Set
$$
 B=(n+1)^{7/2}+(n+b)^2(n+1)\log(2b).
$$
For $j\le c_0 N^{8/9}$ the character on this label has exactly one eigenvalue below $c_1/B$ if $h\mid r$ and none there otherwise. This isolated eigenvalue still satisfies (S1) uniformly. Here $c_0,c_1>0$ are sufficiently small constants. The larger range is a statement within a specified label and translation character. It does not exclude other types of excitation at comparable energies elsewhere. Section 6 gives an exact one-variable equation for $n=2$.

## 2. Interval inputs

Use the marked cover as in [proof.md §4](proof.md). Its coordinates are a mark position $t$ in one orbit of translation by $q$ and an ordered list $W$ of $b$ excursions of total size $n$. Write $Z_b(n)$ for their count. In both models the fixed-mark variance bound (5) holds with the $B$ above. The single-excursion bound costs $C(k+1)^{7/2}$ at size $k$. The mixed-core and positive empty-core energies are at least $c_2 N^{-7/2}$.

For Fredkin these are [transport.md](transport.md) and [proof.md §§2–4](proof.md). For Motzkin the following inputs come from the pinned argument.

* [Sectors §§1–3](https://github.com/JD-AI-Research-Labs/physics-commons-pc90517/blob/b0752404e337022ddfb9e13fba7806e9abe31abc/sectors.md) give the cyclic reduction, penalty and empty-core bounds. [Growth (G4)](https://github.com/JD-AI-Research-Labs/physics-commons-pc90517/blob/b0752404e337022ddfb9e13fba7806e9abe31abc/growth.md) gives the single-excursion bound.
* [The main argument §§1–4](https://github.com/JD-AI-Research-Labs/physics-commons-pc90517/blob/b0752404e337022ddfb9e13fba7806e9abe31abc/proof.md) gives the cover and list transfer. Its estimate (3) bounds the squared jump of split means by $C_s(n+b)/(Z_a(l-1) Z_{b-a}(n-l))$ times the used edge sum.
* We sharpen its summation. [Counts (C6) and §3](https://github.com/JD-AI-Research-Labs/physics-commons-pc90517/blob/b0752404e337022ddfb9e13fba7806e9abe31abc/counts.md) give an exponential with maximum at proportional split times the same prefactor $b/((n+b)\sqrt{n+1})$ up to constants. Thus the split probabilities for $a=\lfloor b/2\rfloor$ satisfy $p_n(i)/p_n(l)\le C_s(a+l)\sqrt{l+1}/((a+i)\sqrt{i+1})$ for $0\le i\le l\le an/b$, and likewise from the right. The sum through $l$ is bounded by $C_s(n+1+(n+1)^{3/2}/\sqrt b)$ as in [transport.md §1](transport.md). The consecutive-count ratio is comparable to $1+b/n$ by Counts §1. This gives (T4) with the factor $s$ in the denominator dropped. The branch summation in [transport.md §4](transport.md) therefore gives exactly the bound with $B$ claimed above.

Write $U$ for the number of visible mobile units. The tour and incidence comparisons of [proof.md (6)–(7)](proof.md) and the [Motzkin proof (5)–(7)](https://github.com/JD-AI-Research-Labs/physics-commons-pc90517/blob/b0752404e337022ddfb9e13fba7806e9abe31abc/proof.md) give, with uniform probability normalization,
$$
 E\ge \frac{1-\cos(2\pi g r/N)}{(N-q)^2}\mathbb E[U|F|^2],
 \qquad 0\le U\le n,\qquad \mathbb E[U\mid t]\ge c_3 n
$$
for a unit vector in the character. Thus on either ring any energy in the full window must have $0<j\le C A$. Indeed the variance off the fixed-mark projection is $O(B A/N^4)\le C c$, so the weighted expectation is at least $c_3 n/2$ and the zero character has only its constant at these scales. The penalty and empty-core bounds exclude the other sectors. These arguments use sufficiently small $c$.

## 3. Gauging the marked cover

Write the ordered survivor positions starting at the mark as integers $x_1<\cdots<x_b<x_1+N$ and $S=\sum x_i$. Choose
$$
 qv\equiv g r\pmod{Nb},\qquad
 \Psi=\exp(2\pi i v S/(Nb)),\qquad \theta=\frac{2\pi g r}{Nb}. \tag{S2}
$$
For $q=g$ use $v=r$. For $q=2,g=1$ invert two modulo the odd $Nb$. The phase $\Psi$ is well defined on the cover and has the desired character. Every covered amplitude with this character is uniquely $\Psi f(W)$, since the mark positions form one translation orbit. Its lift descends to the physical sector precisely when
$$
 e^{2\pi i v/h} f(\operatorname{rot}_d W)=f(W).
 \tag{S3}
$$
Here $\operatorname{rot}_d$ starts the list $d$ survivors later. Indeed changing the mark in this way adds $Nd$ to $S$. Also $h\mid v$ iff $h\mid r$, including odd $h$ in the modular inversion case.

In the uniform inner product of lists the resulting form is
$$
 Q_\theta(f)=\tfrac14\mathbb E_W\sum_{W\to W'}
 |f(W)-e^{i\epsilon\theta} f(W')|^2 .
$$
Retain each directed physical move separately. A crossing of a mobile unit and a survivor shifts that survivor by $q$ or $-q$, giving $\epsilon=1$ or $-1$. All other moves have $\epsilon=0$. In particular the two ends of the list are joined through the marked survivor. The operator $H_\theta$ of this form commutes with cyclic list rotation, and its entries have no dependence on the survivor colors. The fixed-mark estimate gives
$$
 \|u\|^2\le C B Q_0(u)\qquad(\mathbb E u=0). \tag{S4}
$$
Indeed $Q_0$ includes every internal move at fixed mark. There are at most $2n$ directed crossings per list. Reversibility and $|1-e^{i\theta}|\le|\theta|$ therefore give
$$
 Q_\theta(u)\ge\tfrac12 Q_0(u)-C n\theta^2\|u\|^2,\qquad
 Q_\theta(1)\le C n\theta^2.
$$
This follows by splitting the phased difference into the ordinary difference and a remainder on the target value.

When $j\le c_0 N^{8/9}$ we have $b\asymp N$ and
$$
 B n\theta^2\le C\big(j^{9/2}/N^4+j^2\log(2N)/N^2\big).
$$
This is arbitrarily small for small $c_0$ and sufficiently large $N$. It follows by (S4) and the variational principle that $H_\theta$ has exactly one eigenvalue $\lambda<c_1/B$ with a nonzero constant component. On mean-zero vectors $Q_\theta\ge Q_0/4$. The corresponding eigenspace is invariant under rotation, and its vector is fixed by rotation because its mean is nonzero. Hence by (S3) this eigenvalue occurs on the physical label exactly when $h\mid r$.

This also proves exact independence of all admissible core patterns. Complex conjugation exchanges $r,-r$, and reflection with sign exchange handles down cores. For Fredkin the subspace independent of the colors of the matched pairs is invariant. Every uncolored hop permutes the identification of matched pairs, recolorings act trivially and each shape has $s^n$ colorings. On this subspace the matrix is independent of $s$. It contains the constant trial vector and therefore the unique low eigenvalue. The analogous Motzkin restriction retains a factor $s$ for converting two flats to a peak.

## 4. Constant trial energy and fluctuations

Let $L,R$ count excursions beginning and ending with a mobile unit respectively, taking both indicators zero for an empty excursion. The two counts give the numbers of crossings moving a survivor right and left. Put $G=(L+R)/2$, $J=(L-R)/2$. The half-Laplacian gives
$$
 H_\theta 1=(1-\cos\theta)G-i\sin\theta\, J,\qquad
 \lambda_*:=Q_\theta(1)=(1-\cos\theta)\mu,\quad
 \mu=\mathbb E G .
$$
Each prescribed beginning can be removed in $w=s$ color choices for Fredkin and $w=1$ for Motzkin. Denote $D_k=k Z_b(k)/(w Z_b(k-1))$. Counting one and two prescribed distinct beginnings,
$$
 \mathbb E L=\mu=bn/D_n,\qquad
 \mathbb E[L(L-1)]=\frac{b(b-1)n(n-1)}{D_n D_{n-1}}
 \quad(n\ge2).
$$
Reflection gives the same moments for $R$.

Uniformly for $1\le k\le n=o(b)$ we have
$$
 D_k=b+\alpha(k-1)+O(k^2/b),\qquad
 |D_k-D_{k-1}|\le C\quad(k\ge2),\qquad
 \alpha=
 \begin{cases}3&\text{Fredkin},\\1+2s&\text{Motzkin}.\end{cases} \tag{S5}
$$
In Fredkin use $D_k=(2k+b-1)(2k+b-2)/(k+b)$ from (T3). For Motzkin [Counts (C2)](https://github.com/JD-AI-Research-Labs/physics-commons-pc90517/blob/b0752404e337022ddfb9e13fba7806e9abe31abc/counts.md) gives $D_1=b$ and
$$
 D_k=A_k+(4s-1)B_k(k-1)/D_{k-1},\quad
 A_k=\frac{(k+b-1)(2k+2b-1)}{k+2b},\quad
 B_k=\frac{(k+b-1)(k+b-2)}{k+2b}.
$$
Here $A_k=b+3(k-1)/2+O(k^2/b)$, $B_k=b/2+O(k)$, with bounded successive differences of both coefficients. Since $A_k\ge b$ the recurrence first gives $D_k=b+O(k)$, then the stated expansion by substitution. For the increment subtract consecutive recurrences. The bound is $C+C(k/b)|D_{k-1}-D_{k-2}|$ at $k\ge3$, with bounded initial increment. This proves (S5).

Consequently
$$
 \mu=n[1-\alpha(n-1)/b+O(n^2/b^2)],\qquad
 \operatorname{Var}G\le C n^2/b. \tag{S6}
$$
Indeed $\operatorname{Var}L\le\mu-\mu^2/n+C\mu^2/b$ by the second factorial moment and (S5), and likewise for $R$. At $n=1$ both are constant.

A stronger local estimate is available for $J$. Its individual terms $J_i$ from excursions of sizes $k_i$ have conditional mean zero by reversal with sign exchange and vanish identically for $k_i=0,1,2$. For any $u$,
$$
 |\langle J,u\rangle|^2\le C(n^3/b^2)Q_0(u). \tag{S7}
$$
To see this condition on all sizes and all excursions other than $i$. Center $u$ with respect to the remaining excursion. Cauchy–Schwarz and its internal variance bound control the conditional pairing by
$$
 C\,\mathbf 1_{k_i\ge3}(k_i+1)^{7/4}
 \sqrt{\mathbb E_i\sum_{e\ {\rm out\ of\ the\ current\ word,\ internal\ to}\ i}
                 |\nabla_eu|^2},
$$
where $\mathbb E_i$ denotes averaging over excursion $i$. Sum over $i$ and integrate by Cauchy–Schwarz. The sum of internal energies is at most $4Q_0(u)$. For the other factor,
$$
 \Pr(k_i=k)\le Z_1(k) Z_b(n-k)/Z_b(n)\le (C n/b)^k.
$$
Here $Z_1(k)\le(4s)^k$ in Fredkin or $(2s+1)^k$ in Motzkin, and each consecutive inverse ratio is bounded by $C n/(wb)$ by (S5). Thus the sum of $\mathbb E[\mathbf 1_{k_i\ge3}(k_i+1)^{7/2}]$ is $O(n^3/b^2)$, proving (S7).

## 5. Error and ordering

For mean-zero $u$, (S4), (S6), (S7) imply
$$
 |\langle H_\theta 1,u\rangle|^2
 \le C\big[\theta^4 B n^2/b+\theta^2 n^3/b^2\big]Q_0(u).
$$
For a unit vector $a+u$ with constant part $a$, subtract $\lambda_*$ from its energy. The diagonal remainder on $u$ is at least $Q_0(u)/8$ by §3 since $B\lambda_*$ is small. Bounding the cross term by twice the square root above and completing the square gives
$$
 0\le\lambda_*-\lambda\le C\big[\theta^4 B n^2/b+\theta^2 n^3/b^2\big]. \tag{S8}
$$
This avoids multiplying the whole current variance by the slowest relaxation time. The sign difference between outgoing crossing counts only appears in an excursion of size at least three, and can be controlled inside that excursion.

In the stated character range $\lambda_*\asymp n\theta^2$ and $\theta^2 B n/b\le C/b$ by §3. For the needed finer comparison, divide this last relative error by $n^2/N^2$. The ratio is at most
$$
 C\, \frac{r^2 B}{n N^3}
 \le C\left(\frac{j n^{3/2}}{N^3}+\frac{r^2\log(2N)}N\right)=o(1)
$$
uniformly since $j\le c_0 N^{8/9}$. Thus $\lambda=\lambda_*[1+O(n^2/N^2)]$. The trial quotient is
$$
 \frac{\lambda_*}{\gamma_{N,q}}
 = j\left[1-\alpha(n-1)/b+O(n^2/b^2)\right]
      \frac{(N-q)^2}{b^2}\left[1+O(r^2/N^4)\right].
$$
The squared ratio equals $1+2q(n-1)/N+O(n^2/N^2)$. Since $r^2\le c_0N^{8/9}$, the cosine error is absorbed in $O(n^2/N^2)$. This proves (S1) with $\kappa=2q-\alpha$ in the wider character range.

To check the full window, §2 reduced all potential labels there to $j\le C A$, and the upper endpoint lies below $c_1/B$ for small $c$. The expansion implies $|E/\gamma_{N,q}-j|\le C'j^2/N$ throughout this range. Decrease $c$ so that this is below $1/4$. Thus exactly the labels with $j\le A$ and $h\mid r$ occur. Different integers $j$ order the resulting groups of levels. Within one group, after division by $j\gamma_{N,q}$ the correction terms for different $n$ are separated by at least $|\kappa|/N$, and the errors are at most $C'' c^2/N$ each. A further fixed decrease of $c$ proves strict ordering. In particular at $j=4$ the two possibilities $(n,|r|)=(1,2),(4,1)$ on full-period cores already exhibit opposite order between the models.

Every $n,|r|$ with $n r^2\le A$ occurs, since a full-period core exists with one distinguished color. By strict ordering and the exact coincidences of §3, the number of **distinct** energies in this window is therefore
$$
 \sum_{r=1}^{\lfloor\sqrt A\rfloor}\left\lfloor\frac{A}{r^2}\right\rfloor
 = \frac{\pi^2}6 A+O(\sqrt A).
$$
The floor errors and the omitted series tail both cost $O(\sqrt A)$. The multiplicities are obtained by summing the formula in [proof.md §6](proof.md) for both signs of $r$, with the appropriate $g$.

## 6. Exact two-unit eigenvalue

For $n=2$ and any $0<|r|\le N/(2g)$ with $h\mid r$ set $p=\cos\theta$ and
$$
 (a_*,b_*)=
 \begin{cases}(1,1)&\text{Fredkin},\\(s/2,1/2)&\text{Motzkin}.\end{cases}
$$
For sufficiently large $N$ we have $0<p<1$ and $2(1-p)<b_*$, since $|\theta|\le\pi/b$. An exact eigenvalue is the unique root $0<E<2(1-p)$ of
$$
 p\,\sinh x\,\tanh(bx/2)
  = E\left(\tfrac12+\frac{a_*}{b_*-E}\right),
 \qquad
 \cosh x=\frac{1-E/2}{p},\qquad x>0. \tag{S9}
$$

To derive it, work after the gauge of §3, with amplitudes independent of the colors of the matched pairs. For Motzkin this subspace is invariant since each two-flat conversion has $s$ options, each peak has a unique reverse, and all swaps depend only on the shape. For two separated units let $f_l=f_{b-l}$ be the amplitude at cyclic separation $l$ in the list of bins. Use $f_0=f_b$ when both are consecutive in one bin and $f_*$ for the only other shape there, a nested pair in Fredkin or a peak in Motzkin. Rotationally invariant functions of these data form an invariant subspace. This subspace obeys (S3) since $h\mid r$. In the character range $j\le c_0 N^{8/9}$ it contains the isolated low eigenvalue since it contains the constant trial vector.

Each separated configuration has four crossings. The two ways to increase the separation have opposite phases, as do the two ways to decrease it. At contact only the two outer crossings remain. A double peak interconverts with the nested shape by two distinct one-letter hops, each of weight $1/2$, and the two-flat conversion has the multiplicities above. Recolorings contribute zero. This yields
$$
 \begin{aligned}
 E f_l &= 2 f_l-p(f_{l-1}+f_{l+1}),&&1\le l\le b-1,\\
 E f_0 &= f_0-p f_1+a_*(f_0-f_*),\\
 E f_* &= b_*(f_*-f_0).
 \end{aligned}
$$
The lowest eigenvalue in this subspace is bounded above by the trial energy $\lambda_*=\mu(1-p)$, which is strictly below $2(1-p)$ because the one-bin configurations have positive weight and fewer crossings. This minimum is positive by the nonconstant character and connectivity. Hence $x$ exists. The symmetric first recurrence gives $f_l$ proportional to $\cosh((b/2-l)x)$, including the endpoints, with nonzero coefficient since $E<b_*$. Substituting $f_1/f_0=\cosh x-\tanh(bx/2)\sinh x$ and $f_*/f_0=b_* /(b_*-E)$ gives (S9). The left side decreases strictly to zero over the interval, while the right side increases strictly from zero. This proves uniqueness.
