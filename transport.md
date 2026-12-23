# Peak transfer and variance on a linear interval

All estimates use absolute constants, including when the number of colors $s$ varies. We use the [local moves in PC-90609](https://github.com/OpenRSI-Foundation/physics-commons/issues/4601). A hop slides an intact peak $P_a=u_a d_a$ past any one letter. A recoloring changes the color of a peak. Edges retain the location and type of move. Write $\nabla_e F$ for the difference between endpoint values and use squared modulus for complex variances.

An excursion is a properly matched colored Dyck word. Its size is its **number of pairs**. A list of $b\ge1$ excursions, of total size $n$, has $b-1$ prescribed single up letters between consecutive excursions. The letters have fixed order and colors, and can move by hops. We use moves internal to this interval. Matching by stack identifies the unpaired separators, so the list can be read from the word. One can use down separators instead by reversing the word and exchanging up and down.

We prove
$$
 \operatorname{Var} F \le
 \frac{C}{Z_b(n)}
 \left[(n+1)^{7/2}+(n+b)^2(n+1)\log(2b)\right]
 \sum_{e\ {\rm internal}}|\nabla_eF|^2, \tag{T1}
$$
where $Z_b(n)$ is the number of lists and variance uses uniform probability. The coefficient in brackets is at most $C'(n+b)^{7/2}$. The second term is useful in the dilute regime $n\ll b$.

The open single-excursion exponent has a precedent in [Caraceni and Stauffer, Theorem 4](https://arxiv.org/pdf/1809.05092#page=21), with discrete-time normalization and constants depending on color count. The proof here adapts the multiscale variance argument in the [periodic Motzkin analysis](https://github.com/JD-AI-Research-Labs/physics-commons-pc90517/tree/b0752404e337022ddfb9e13fba7806e9abe31abc). We give all estimates, using exact Catalan counts and a coupling that keeps the moving pair's color throughout.

## 1. Counts, interlacing and tails

Let $D(z)=1+szD(z)^2$ have constant term one, by the first-return decomposition. With $M_n=Z_1(n)$, Lagrange inversion of $D-1=sz(1+(D-1))^2$ gives the count also used by [Kuang, §2](https://github.com/fykuang02/PC-90609/tree/v1)
$$
 Z_b(n)=[z^n]D(z)^b=s^n\frac b{2n+b}\binom{2n+b}n,\qquad
 M_n\asymp (4s)^n(n+1)^{-3/2}. \tag{T2}
$$
The estimate follows from Stirling's bounds. For $n\ge1$ the successive ratio divided by $s$ is
$$
 R_b(n)=\frac{Z_b(n)}{sZ_b(n-1)}
 =\frac{(2n+b-1)(2n+b-2)}{n(n+b)}
 =4+\frac{(b-1)(b-2)-6n}{n(n+b)}
 \asymp 1+b/n. \tag{T3}
$$
For real $n\ge1,b\ge1$, the derivative in $b$ has sign of $(2b+3)n+b^2-2>0$. For fixed integer $b\ge1$, the derivative in $n$ has sign of $6n^2-(b-1)(b-2)(2n+b)$. Thus the ratio decreases and then increases, either part possibly empty.

Split any $b=a+c$ with $a,c\ge1$. Write
$$
 p_n(l)=\frac{Z_a(l)Z_c(n-l)}{Z_b(n)},\quad 0\le l\le n ,
$$
for the probability of left size $l$. For $l<n$, the ratio $p_n(l)/p_{n-1}(l)=R_c(n-l)/R_b(n)$ starts below one and has at most one change from below to above one, with no return below one. The additional mass at $l=n$ gives stochastic domination of the size at total $n-1$ by that at $n$. Applying this also to the right size gives
$$
 \Pr_n(l\le j)\le\Pr_{n-1}(l\le j)\le \Pr_n(l\le j+1).
$$
Hence a common uniform quantile couples sizes at consecutive totals so that exactly one group loses one pair.

For $a=\lfloor b/2\rfloor$, $c=b-a$, let $L_j=\sum_{i\le j}p_n(i)$ and $T_j=\sum_{i\ge j}p_n(i)$. For $1\le l\le n$ we need
$$
 \frac{L_{l-1}T_l Z_b(n)}{s Z_a(l-1)Z_c(n-l)}
 \le C(1+b/n)\left[n+1+\frac{(n+1)^{3/2}}{\sqrt b}\right]. \tag{T4}
$$
Indeed, for $x\ge0$, let
$$
 J(b,x)=(2x+b)\log(2x+b)-x\log x-(x+b)\log(x+b)
$$
with $0\log0=0$. Stirling's bounds, also checking $n=0$, give
$$
 s^{-n} Z_b(n)\asymp \frac{b}{(n+b)\sqrt{n+1}}\exp J(b,n).
$$
The sum $J(a,x)+J(c,n-x)$ is nondecreasing up to $x=an/b$, then nonincreasing. The derivative in the second argument of $J(b,x)$ is $\log(4+b^2/(x(x+b)))$, decreasing in $x/b$. Consequently for $0\le i\le j\le an/b$,
$$
 p_n(i)/p_n(j)\le C\frac{a+j}{a+i}\sqrt{\frac{j+1}{i+1}}.
$$
For $j\le a$ summation costs $O(j+1)$. For $j>a$ use $\sum_{i\ge0}[(a+i)\sqrt{i+1}]^{-1}\le C/\sqrt a$ by splitting at $a$. Thus $L_j/p_n(j)\le C(n+1+(n+1)^{3/2}/\sqrt b)$ on this side, and the same bound holds for $T_j/p_n(j)$ when $j\ge an/b$ by interchanging groups. If $l-1\le an/b$, the left side in (T4) is $(L_{l-1}/p_n(l-1))T_l R_c(n-l+1)$ with $n-l+1\ge n/3$. Otherwise write it as $L_{l-1}(T_l/p_n(l))R_a(l)$ with $l\ge n/3$. This proves (T4).

## 2. Coupled removal and transfer

There is a coupling of uniform lists of sizes $n\ge1$ and $n-1$ in which deleting a single visible peak from the former gives the latter. The deleted color is uniform and independent of the shortened list.

For $b>1$ use the split coupling in §1. Keep the unchanged group and recurse on the shrinking group, using independent uniform fillings conditional on the sizes. For $b=1$ the claim at size one is immediate. At $n>1$ write the excursion as $u_i U d_i V$ with uniform outer color and a list of two excursions $(U,V)$ of total size $n-1$. Keep the outer color and use the same split coupling to reduce the total to $n-2$. This gives the two uniform marginals by induction. Selection uses only the uncolored shape and independent randomness, so the color assertion follows from independent uniform coloring of all matched pairs.

To realize this without deleting letters, slide the chosen peak intact to the desired end. It passes through enclosing pairs and separators by single-letter hops. Conversely one may insert an independent uniformly colored peak from an end by reversing the joint path conditional on the shorter list and this color. For each fixed edge the expected number of traversals on the removal path is at most
$$
 \frac1{s Z_b(n-1)}. \tag{T5}
$$
The path is monotone in the peak position. The local move and slide direction determine the intermediate word and the moving peak, even if colors coincide. Continuing to the end determines the shorter list and the color. This gives (T5) without a sum over possible starting positions.

In particular, take two independent uniform lists of $a,c$ excursions of sizes $l\ge1,n-l$, with a separating letter. Remove a peak to the right of the first list, hop it through the letter and insert from the left into the second list. The endpoint lists are independent uniform of sizes $l-1,n-l+1$. The argument works for either sign of the intervening letter and also in reverse. Each path takes $O(n+a+c)$ moves. During removal the unchanged right list contributes its inverse count, at crossing the two shorter lists and color are independent uniform, and during insertion the shortened left list contributes its inverse count. Hence the expected number of traversals of each edge in a given stage is at most
$$
 \frac1{s Z_a(l-1)Z_c(n-l)}. \tag{T6}
$$
Before crossing the sizes remain $l,n-l$ and afterwards $l-1,n-l+1$. For any two coupled endpoint classes the squared difference of their means is bounded by the expected squared path difference, by Jensen's inequality. Cauchy–Schwarz bounds the latter by the maximum path length times the sum over edges of squared gradients weighted by expected traversals.

## 3. One excursion

We first show (T1) at $b=1$ with just $(n+1)^{7/2}$. Split by the first primitive component $u_i U d_i$ of size $l$ and its outer color $i$. Given a class $(l,i)$ the interior and remainder are independent uniform of sizes $l-1,n-l$. Denote the class means by $f(l,i)$. The marginal probability of $l$ is $sM_{l-1}M_{n-l}/M_n$, and the outer color is uniform.

To control the variance of class means compare $f(l,i)$ to $f(1,i)$ and then to the average of $f(1,i)$ over colors. The second cost is bounded by
$$
 \frac{1}{s^2 M_{n-1}}\sum_{e\ {\rm recoloring\ first\ peak}}|\nabla_e F|^2
 \le\frac{4}{M_n}\sum_{e\ {\rm recoloring\ first\ peak}}|\nabla_e F|^2 .
$$
Here we used the variance formula for uniform colors, keeping the remainder identical, and (T3). For the first comparison telescope along $l$ with Cauchy–Schwarz, costing at most $n/s$ times the sum over $i$ and $l\ge2$ of $|f(l,i)-f(l-1,i)|^2$. Transfer one peak from the interior to the remainder over $d_i$ by §2. The squared mean difference costs at most
$$
 \frac{C n}{s M_{l-2} M_{n-l}}\sum_{e\ {\rm used}}|\nabla_e F|^2 .
$$
Each edge is used in only a bounded number of these comparisons, since its endpoints give one of the two consecutive sizes and the same outer color. In particular there is no color multiplicity. From (T2),
$$
 \frac{M_n}{s^2 M_{l-2} M_{n-l}}\le C \min(l,n-l+1)^{3/2}.
$$
Thus the full cost for an edge, at an endpoint with first size $l_*$ including the recoloring case, is at most
$$
 \frac{C}{M_n} n^2\min(l_*,n-l_*+1)^{3/2}. \tag{T7}
$$
We absorbed a factor two from the two comparisons and used that neighboring minima differ by at most one.

Conditional variance is at most the sum of the two internal variances averaged over the sibling, by independence. Recurse on each. In counting units the class probability times the probability of the fixed sibling is the child count divided by $M_n$. Hence the denominator of (T7) at any node becomes the original $M_n$. For a fixed edge choose an endpoint and parse it recursively. All nodes that can charge this edge lie on one branch, since they must contain the changed block. At a node of size $j$ and first size $l_*$, the next node has size at most $\max(l_*-1,j-l_*)$. Thus the minimum in (T7) is at most the size loss, taking the final loss equal to the last node's size. The losses sum to at most $n$. The total charge is at most $C n^2 n^{3/2}/M_n$, proving the single-excursion estimate, with the size-zero case trivial.

## 4. A list with separators

For $b\ge2$, $n\ge1$ split into the two nearly equal groups of (T4). The variance of the conditional means $G(l)$ is at most
$$
 n\sum_{l=1}^n L_{l-1}T_l |G(l)-G(l-1)|^2
$$
by telescoping between two independent split sizes. Apply (T6) and path Cauchy–Schwarz. An edge enters at most two neighboring comparisons because the split size is intrinsic. By (T4) the charge times $Z_b(n)$ per edge is at most
$$
 C(n+b)^2\left[n+1+\frac{(n+1)^{3/2}}{\sqrt b}\right].
$$
For the conditional variance recurse on the two independent groups, averaging over their siblings as above. When $n=0$ the word is fixed. Otherwise internal edges again come from one branch of a binary division of the list in an endpoint word. All ancestor separators outside that group are fixed. The denominators cancel exactly as in §3.

The branch has length $O(\log(2b))$, and the sum of inverse square roots of its successive bin counts is bounded by an absolute constant because each child has at most $2/3$ of its parent's count. The first term therefore costs at most $C(n+b)^2(n+1)\log(2b)$. To sum the second term, at a node with $j$ pairs and $k\ge2$ bins bound
$$
 (j+k)^2(j+1)^{3/2}/\sqrt k
 \le C\left((n+1)^{7/2}/\sqrt k + k^{3/2}(n+1)^{3/2}\right).
$$
The first summand has bounded geometric weight. The sum of the second is $O(b^{3/2}(n+1)^{3/2})\le C(n+b)^2(n+1)$. Adding the final one-excursion cost proves (T1).
