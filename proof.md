# The gap and a growing window of low energies in the periodic colored Fredkin chain

### Result

Use precisely the Hamiltonian of [PC-90609](https://github.com/OpenRSI-Foundation/physics-commons/issues/4601), with $N$ numbered sites on the ring and $s\ge2$ colors. Write $T_2$ for the clockwise translation by two sites. For an undirected local hop $P_a x\leftrightarrow x P_a$ or recoloring $P_a\leftrightarrow P_b$, $P_a=u_a d_a$, the energy is $\tfrac12|\nabla_eF|^2$ in counting norm. Each neighboring $u_a d_b$ with $a\ne b$ adds $|F(w)|^2$. All sites are used, including moves across the numbering cut. Let
$$
 g=\gcd(2,N),\qquad \gamma_N=1-\cos\frac{2\pi g}{N(N-2)}.
$$

**Theorem.** For all sufficiently large $N$, uniformly in $s\ge2$, the smallest positive energy of the full Hamiltonian is **exactly $\gamma_N$**.

More generally, there are absolute constants $c,C>0$ with the following property. For every integer $1\le A\le c\sqrt N$, the eigenvalues in
$$
 \big(0,(A+1/2)\gamma_N\big)
$$
are indexed, with multiplicity, by exactly these data:

* A nonempty single-direction cyclic core with $b=N-2n$ surviving letters, $n\ge1$ removed pairs. For $N$ even keep the site parity attached to each surviving letter. Count cores up to cyclic rotation with any decorations attached. Let $d$ be the minimal positive period of this decorated list and $h=b/d$.
* A nonzero integer $r$ divisible by $h$, with $j=n r^2\le A$.

There is one eigenvalue per label in this window. It belongs to the character $e^{2\pi i g r/N}$ for translation by two in the sense $F(T_2 w)=e^{2\pi i g r/N}F(w)$. It satisfies
$$
 \left|\frac{E}{\gamma_N}-j\right|\le \frac{C j^2}{N}. \tag{1}
$$
In particular the gap occurs precisely in the sectors with one pair and full decorated period, at $r=\pm1$.

The classification of words is due to [Titov, #5222](https://github.com/OpenRSI-Foundation/physics-commons/issues/5222) and [Du, #5309](https://github.com/OpenRSI-Foundation/physics-commons/issues/5309). [Kuang, #5539](https://github.com/OpenRSI-Foundation/physics-commons/issues/5539) computed the one-pair spectra and the upper bound $\gamma_N$, and proposed a survivor-position phase for primitive cores. We establish the global lower bound and identify all branches in the indicated window. We adapt the separation of internal fluctuations and physical translation from the [corresponding Motzkin analysis](https://github.com/JD-AI-Research-Labs/physics-commons-pc90517/tree/b0752404e337022ddfb9e13fba7806e9abe31abc). In the Fredkin chain each mobile peak carries a color and translation proceeds in steps of two. This affects both the frequencies and the identification of repeated cores.

## 1. Sectors

Cancel adjacent same-color peaks cyclically until none remains. Available cancellations are disjoint and commute, giving unique indexed survivors by induction. A linear gap between consecutive survivors reduces to empty and is a correctly colored Dyck excursion. Conversely any such filling of an irreducible core gives exactly these survivors. Across a move first cancel the indicated peak on both sides. Remaining letters have the same order and the bypassed letter moves two sites. Hence the cyclic core and its parities for even $N$ are invariant. Individual survivors are tracked bijectively through each move.

Empty reduction is possible only for even $N$. The site parity of the up letter in the last cancellation is well defined. Original parities alternate after every deletion, and commuting two deletions can change the last pair only when both exhaust four letters, in which case both up letters have the same parity. This parity is also invariant by cancelling the moving peak first on both sides. Words with no visible peak are frozen.

Every mismatch of physically neighboring letters survives since neither can be deleted while they are neighbors. A mixed core has a cyclic up-down adjacency whose colors differ. All words with that core will be treated with the penalty in §2. Empty and single-direction cores have no penalty. For clarity the variance arguments below will themselves imply the required connectivity within each surviving mobile label.

We use the transfer bounds (T5)–(T6) and variance estimate (T1) of [transport.md](transport.md). Its $Z_b(n)$ counts $b$ excursions of total size $n$ in pairs and $M_n=Z_1(n)$. We write $\mathcal E$ for the Hamiltonian quadratic form. All comparison constants below are absolute.

## 2. Mixed cores

For functions supported on mixed cores we claim
$$
 \sum_w|F(w)|^2\le C N^{7/2}\mathcal E(F). \tag{2}
$$
Mark a cyclic up-down adjacency in the core. Give each copy weight $1/q$ where $q\ge1$ is the number of such adjacencies. Moves transport the marks bijectively with the same weights. Fix the marked up position, both colors, and everything except the segment of the form
$$
 u_a\,U\,d_b\,V,\qquad a\ne b ,
$$
ending just before the next survivor, possibly the marked up again. Fix $k=|U|+|V|$ in pairs. Each pair of excursions of this total size occurs once in the group. The number of fillings is $Z_2(k)=M_{k+1}/s$ and $q$ is constant. In particular (T2) implies
$$
 Z_2(k)/M_k\le 4,\qquad
 Z_2(k)/(s M_{l-1}M_{k-l})\le C(k+1)^{3/2}\quad(1\le l\le k).
$$

Starting uniformly within a group, shrink the size $l$ of $U$ one by one to zero, transferring through $d_b$ into $V$ by (T6). At each visited size the conditional law is uniform. At zero the two marked letters are physically adjacent and pay the unit penalty. By Cauchy–Schwarz across at most $k$ transfers and the final value, the group mean of $|F|^2$ is bounded by $k+1$ times the sum of the mean square at zero and the expected squared differences in the successive transfers. We may include each size with weight one since its visiting probability is at most one. A transfer at $l$ costs at most
$$
 \frac{C(k+1)}{s M_{l-1} M_{k-l}}\sum_{e\ {\rm used\ at}\ l}|\nabla_e F|^2
$$
by the path bound. During it the marked group is unchanged and the size is $l$ or $l-1$. Thus each edge is used in at most two such estimates. Multiply by $Z_2(k)/q$ and sum over groups. The weights on copies of any edge sum to one, and those paying the diagonal penalty at a word sum to at most one. This proves (2), also when $k=0$.

## 3. Empty core

At $N=2m$ consider either fixed parity of empty reduction. A word here is a cyclic concatenation of primitive excursions $u_i U d_i$. Their boundary cuts are exactly the global minima of cyclic height. Indeed cutting there gives a nonnegative path, whose matches have the right colors by uniqueness of the color-blind deletion pairs (the same disjoint commutation argument). The starts of all primitives have the same parity, that of the final up in a deletion order that leaves a chosen outer pair for last.

Fix one physical site. The primitive containing it has size $l$, outer color $i$ and offset $2a+\epsilon$ of the site from its start, where $\epsilon\in\{0,1\}$ is fixed by parity and $0\le a\le l-1$. A class $(l,a,i)$ consists of independent interior and exterior excursions of sizes $l-1,m-l$. This is a bijection even at $l=m$. The number of words in the sector and probabilities of sizes satisfy
$$
 Z=s\sum_{l=1}^m l M_{l-1}M_{m-l}\asymp m M_m,\qquad
 p_l^{-1}=\frac{Z}{s l M_{l-1}M_{m-l}}\le C m^{3/2}. \tag{3}
$$
For the first comparison use $l\le m$ in the first-return count and retain $l=m$ for a lower bound. For the second use (T2) to get $C m^{-1/2}\sqrt l\,(m-l+1)^{3/2}$. The conditional variances within the classes cost at most $C m^{7/2}$ times the normalized edge sum by independence and (T1) for one excursion.

For the means of the classes, shrink the primitive to size one while keeping the fixed site. For $l>1$, shrink at the left with probability $a/(l-1)$ and at the right otherwise. On the left the new offset index is $a-1$, on the right it is $a$. A uniform index remains uniform since the incoming probabilities from $a'$ and $a'+1$ sum to $l/(l-1)$ for every target $a'$. The color remains uniform. At size one finish by replacing the mean at that color by the average of the size-one means.

Realize each shrink by a transfer from the inside over the selected endpoint into the exterior, keeping the outer color. It stays in the old class up to the crossing, then in the new one. The squared mean difference costs at most
$$
 \frac{C m}{s M_{l-2} M_{m-l}}\sum_{e\ {\rm used}}|\nabla_e F|^2 .
$$
Each starting class of a shrink is visited with probability at most $1/(s l)$. Each edge can belong to only boundedly many comparisons since its endpoints give the possible adjacent levels and offsets, and the same outer color. Telescoping costs a factor at most $m$ by Cauchy–Schwarz. Thus after multiplication by $Z$ the charge per edge is at most $C m^2\max_l p_l^{-1}$ by (T3). The final color average uses recolorings of the peak at the fixed site. The variance of the size-one means across colors costs at most $1/(s^2 M_{m-1})$ times that edge sum, by Jensen with identical exterior and the uniform variance formula. After the same multiplication and telescoping factor this costs $m Z/(s^2 M_{m-1})\le m p_1^{-1}$. These comparisons control variance since the mean square deviation from any common constant dominates variance.

This proves on each parity sector
$$
 \sum_w|F(w)-\overline F|^2\le C N^{7/2}\mathcal E(F), \tag{4}
$$
where $\overline F$ is its uniform mean. In particular only the constant has zero energy there.

## 4. A single surviving direction

Now $b,n\ge1$, $N=b+2n$. Take an up core. Reversing the word and exchanging signs handles down cores and sends $r$ to $-r$, preserving the conclusions. Fix a representative of its decorated cyclic list. Mark the survivor starting the chosen representative. There are exactly $h=b/d$ choices per word. Work on this cover where the mark is part of the word and transported by moves. Counting norms squared and energies of lifted functions are both multiplied by $h$. A marked word consists of its mark position $t$ in a single orbit under addition of two modulo $N$, and the $b$ excursions of total size $n$ read clockwise after successive survivors. The orbit has size $N/g$.

Let $P$ average over the $Z_b(n)$ fillings at fixed $t$. Cutting at the mark, the remaining $b-1$ separators are unpaired letters. Thus all internal moves of (T1) are available without touching the mark. On this cover
$$
 \|F-PF\|_2^2\le C B_{b,n}\mathcal E(F),\qquad
 B_{b,n}=(n+1)^{7/2}+(n+b)^2(n+1)\log(2b)\le C'N^{7/2}. \tag{5}
$$
In particular a function of zero energy on the cover depends only on $t$. Whenever a visible peak is moved clockwise past the other $N-2$ letters, the result is the whole word translated by $-2$, including the mark. At least one such peak exists, so the function is constant. This gives connectivity also on the physical label.

Consider a lifted function of norm one in the character $r$ for translation $T_2$, with $-N/(2g)<r\le N/(2g)$. The operator $P$ commutes with this translation. Write $U(w)$ for the number of visible peaks. Sliding each possible peak all the way around gives
$$
 E:=\mathcal E(F)\ \ge\
 \frac{1-\cos(2\pi g r/N)}{(N-2)^2}
 \sum_w U(w)|F(w)|^2. \tag{6}
$$
Indeed the squared endpoint difference is $2(1-\cos(2\pi g r/N))|F(w)|^2$. Telescope along each path at cost $N-2$. Each unordered hop has a unique orientation taking the indicated peak clockwise. At any specified step it determines the moving peak and current marked state, hence by reversing the preceding hops the unique starting state and original peak. Thus the congestion is at most $N-2$. The edge sum is at most twice the energy, proving (6).

At fixed $t$ the uniform mean count is
$$
 \overline U=(N-2)s\, Z_b(n-1)/Z_b(n)=\frac{n(N-n)}{N-1}. \tag{7}
$$
Deleting a marked peak gives a shorter list. There are $2(n-1)+b=N-2$ slots to insert it back and $s$ color choices. Formula (T3) gives the equality. Also $0\le U\le n$. For $\delta^2=\|F-PF\|_2^2$ the sum in (6) differs from $\overline U$ by at most $2n\delta+n\delta^2$ by Cauchy–Schwarz. A useful sharper lower bound comes from
$$
 \|(n-U)^{1/2}F\|_2^2\le 2(n-\overline U)\|PF\|_2^2+2n\delta^2.
 \tag{8}
$$

## 5. Which translation characters occur at low energy?

Put $H=(A+1/2)\gamma_N$. Take $c$ small enough in the theorem, and $N$ sufficiently large. Then $H\le C c N^{-7/2}$ and by (2), (4) and the frozen penalties any positive energy below $H$ occurs in a single-direction mobile sector. Each such mobile label is invariant under $T_2$, which commutes with the Hamiltonian. We may therefore take eigenvectors separately in these labels and their translation characters. On the spectral subspace below $H$ of such a label and character, (5) gives $\delta\le1/20$ for every lifted unit vector if $c$ is small enough. The range of $P$ within the character on the cover has dimension one. Therefore the spectral subspace in the physical label has dimension at most one, including zero. The $r=0$ subspace already contains the constant.

For a positive eigenvalue $E<H$, (7) gives $\overline U\ge n/2$, so the sum in (6) is at least $n/3$. The sine bound for $|2\pi g r/N|\le\pi$ yields
$$
 j=n r^2\le C E/\gamma_N\le C' A. \tag{9}
$$
Consequently $n\le C\sqrt N$. In this range the coefficient in (5) satisfies $B_{b,n}\le C n N^2\log(2N)$, since $n^{5/2}\le C N^{5/4}$. It follows that
$$
 \delta^2\le C\, n\log(2N)/N^{3/2}\le C' n/N .
$$
Substituting in (8) and using (7), the peak-weighted sum in (6) is at least $n(1-C n/N)$. By Taylor expansion of the cosines,
$$
 E/\gamma_N\ge j\left[1-C(n/N+r^2/N^2)\right]\ge j-C'j^2/N. \tag{10}
$$

We must still account for multiple marks on the same physical word. The map $D_a$ advancing the mark by $ad$ survivors, for $0\le a<h$, preserves counting measure. The lifted $F$ is invariant under it. Let $K$ be the number of pairs skipped, with $0\le K\le n$. The mark advances by $ad+2K$ physical sites. Write $\chi$ for a unit-modulus character on allowed mark positions with $\chi(t+2)/\chi(t)=e^{2\pi i g r/N}$. Since $PF$ is proportional to $\chi(t)$, the change in $\chi$ under $D_a$ matters. Uniformly in words and $a$,
$$
 \frac{\chi(t+ad+2K)}{\chi(t)}
 =
 \begin{cases}
 e^{2\pi i r a/h}+O(|r|n/N),& N\ \text{even},\\[2pt]
 e^{2\pi i r a(h+1)/(2h)}+O(|r|n/N),& N\ \text{odd}.
 \end{cases} \tag{11}
$$
For even $N$, $d$ is even, giving $(ad+2K)/2$ steps. For odd $N$, $d,h$ are odd and $(ad+2K+aN)/2$ steps are valid. In each case use $d=(N-2n)/h$. The error is $o(1)$ by (9).

If $h$ does not divide $r$, the leading factors in (11) range over a nontrivial group of roots of unity, since $(h+1)/2$ is coprime to odd $h$. Some $a$ therefore gives distance at least one from unity, by averaging their real parts. This contradicts
$$
 \|PF\circ D_a-PF\|_2\le2\delta,\qquad \|PF\|_2^2=1-\delta^2 .
$$
Hence $h\mid r$. This use of every equivalent mark is needed even for long repeated strings.

## 6. Matching trial modes and the exact bottom

Conversely take any indicated core, $r\ne0$, $h\mid r$, $j=n r^2\le A$. At a chosen mark lift the survivor positions in order to
$$
 x_1<x_2<\cdots<x_b<x_1+N.
$$
Write $S=\sum x_i$. Changing the common lift adds a multiple of $Nb$ and advancing the mark by $d$ adds $Nd$. Thus $S\bmod Nd$ is well defined on the physical word. Since $\gcd(2,Nd)=g$, choose an integer $v$ with
$$
 2v\equiv g(r/h)\pmod{Nd}.
$$
The mode $F(w)=\exp(2\pi i vS/(Nd))$ then has the required character, as translation by two adds $2b$ to $S$. The modular choice of $v$ permits the smallest frequency also for odd $N$.

A hop crossing a survivor changes $S$ by $\pm2$ modulo $Nd$. Indeed the survivor passes over the peak only, and the same marked survivor and its order can be retained using integer lifts through the numbering cut. A hop crossing a letter that does not survive changes no survivor position, as seen by deleting the moving peak first. Recolorings also have zero cost. At most $2n$ directed hops start at each word. With the half-projector normalization and both directions counted, the Rayleigh quotient is at most
$$
 n\left(1-\cos\frac{2\pi g r}{Nb}\right)
 \le \gamma_N\left(j+Cj^2/N\right). \tag{12}
$$
Here $b=N-2n$ and $n\le c\sqrt N$, so $(N-2)^2/b^2\le1+C n/N$. This gives the bound using $1-\cos x\le x^2/2$ and the expansion for $\gamma_N$.

All constants in (9)–(12) can be taken independent of sufficiently small $c$. Decrease $c$ so that both error terms $Cj^2/N$ in (10), (12) are below $1/4$ whenever $j\le\max(1,C')A$ with $C'$ from (9). Every candidate label then supplies an eigenvalue below $H$ by (12), positive since its character is nonconstant. By §5 it supplies exactly one. Conversely (9)–(10) and integrality force $j\le A$ for any positive energy below $H$. This proves (1).

At $A=1$ the only options are $n=1$, $r=\pm1$ and $h=1$. At fixed peak color the one-pair graph is a cycle of length $N(N-2)/g$ here, as in [Kuang, §3](https://github.com/fykuang02/PC-90609/tree/v1). The peak start and gap index after a survivor both increase by one on a clockwise hop, with moduli $N$ and $N-2$ and one parity condition if $N$ is even. This exhausts their joint orbit since their greatest common divisor is $g$. Color changes give a separate complete-graph half-Laplacian with nonzero eigenvalue $s/2$. Thus the lowest positive energy in this sector is exactly $\gamma_N$ for large $N$. A core with one letter of color two among otherwise color-one ups has full period. This proves the claimed global equality.

### Multiplicities

For each admissible signed $r$ and $n$, sum over $h$ dividing both $b/g$ and $|r|$. The number of sectors for that $h$ is
$$
 2\,\frac1k\sum_{a\mid k}\mu(a)(s^g)^{k/a},\qquad k=\frac{b}{g h},
$$
where $\mu$ is the Möbius function. Indeed primitive lists of length $k$ use a single color per letter at odd $N$ and an even-odd color pair at even $N$. Among $(s^g)^k$ lists subtract all smaller periods by Möbius inversion and divide by $k$ for the starting point. The factor two counts both directions. Each such sector contributes one level for that $r$, even when its energy coincides with another level.
