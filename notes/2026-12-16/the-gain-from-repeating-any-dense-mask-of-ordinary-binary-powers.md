# The gain from repeating any dense mask of ordinary binary powers

Let $p$ be prime, $Q=\ln p$, $n=\lceil\log_2p\rceil$, and let $x$ have order at least $n$ in $\mathbb F_p^\times$. Choose any mask $J\subseteq[0,n)\cap\mathbb Z$, let $m=|J|$, $\eta=m/n$, and write $A$ for the distinct binary sums on its positions. The second block repeats exactly the same mask on positions $n+J$. Measure the additional count by

~~~math
              v=\ln\frac{|A+x^n A|}{|A|}.
~~~

Put $F(t)=(\ln t/\ln\ln t)^3$ for sufficiently large $t$, with a positive increasing extension on bounded arguments. Write $\mathcal D=\liminf_{\deg\alpha\to\infty}F(\deg\alpha)\ln M(\alpha)$ over nontorsion algebraic units. The Dobrowolski–Louboutin lower bound gives $\mathcal D\ge9/4$, with $+\infty$ allowed. [Constant and native entropy estimate](one-bit-growth-in-terms-of-the-measured-curvature-of-ordinary-subset-sums.md)

**Theorem.** Fix $0<\eta_0\le1$ and $0<\epsilon<1$. At every sequence of primes tending to infinity, every choice of the multipliers above and every choice of masks satisfying
$\eta\ge\eta_0$ and $\ln|A|\le(1-\epsilon)\eta Q$ obey

~~~math
          v\longrightarrow\infty,\qquad
          \liminf \frac{F(v)v}{m}\ge\mathcal D.                           \tag{1}
~~~

In particular, fix any $0<c<\mathcal D$. At all sufficiently large primes, if even one mask of density $\eta\ge\eta_0$ has $v\le c m/F(n)$, it has more than $p^{(1-\epsilon)\eta}$ distinct ordinary sums. The full word contains these sums. On any sequence under the same density hypothesis with $\ln|A|\le(1-\epsilon)\eta Q$ and bounded $F(v)v/m$, the full support in fact has size $e^{o(n)}$.

There is a bound without any density or minimum size condition. For **every nonempty mask** at the same fixed normalized deficit,
~~~math
                       \liminf \frac{F(n)v}{m}\ge\frac{\mathcal D}{2}.     \tag{4}
~~~
The right side strengthens to $\mathcal D$ when $\ln|A|/m\to0$. Thus a measured gain $v\le c m/F(n)$ with fixed $0<c<\mathcal D/2$ forces more than $p^{(1-\epsilon)m/n}$ endpoints on the mask. This is exponential in its own number of sites. The sharper measured-scale bound (1) also holds if $\eta F(n)/\ln n\to\infty$, allowing the density to tend to zero.

For $J=[0,n)$ one measures $\ln(Y_{2n}/Y_n)$ with $Y_j$ the full ordinary count at width $j$. In this case the coefficient $\mathcal D$ is sharp when finite. Earlier estimates give the full-block lower bound up to an absolute constant at fixed deficit and the sharp comparison at a native polynomial. The proof below handles a mask chosen after observing the residues, with the same coefficient per retained site. [Full-block gcd estimate](../2026-12-09/what-one-slow-doubling-determines-about-all-binary-collisions.md) · [Sparse dictionaries for the native gain](../2026-12-09/what-one-binary-doubling-gains-from-sparse-words-on-longer-intervals.md)

## Propagating one pair of blocks

For a finite centrally symmetric set $A$ in an abelian group, an automorphism $\lambda$ and $K=|A+\lambda A|/|A|$, put $A_k=\sum_{i=0}^{k-1}\lambda^i A$. Then

~~~math
                          |A_k|\le |A|K^{2k-1}\qquad(k\ge2).              \tag{2}
~~~

Choose a nonempty $X\subseteq A$ minimizing $|X+\lambda A|/|X|$. Petridis's Plünnecke argument gives $|X+2(\lambda A)|\le K^2|X|$, where $2B=B+B$. Central symmetry allows $X$ to be replaced by $-X$ in that cardinality. Also $|2A|\le K^2|A|$ by Plünnecke–Ruzsa with base $\lambda A$. Choose one representation $s=\sum_i b_i$, $b_i\in\lambda^i A$, per endpoint. For arbitrary $a_i\in\lambda^i X$ at the $k-1$ boundaries record

~~~math
          b_0+a_0,\quad (b_i+a_i-a_{i-1})_{1\le i\le k-2},
                    \quad b_{k-1}-a_{k-2}.
~~~

The record sums to $s$, recovering the chosen $b_i$ and then the $a_i$. Its first entry has at most $K^2|A|$ choices. Each interior entry lies in a translate or image of $2(\lambda A)-X$ or a subset thereof, giving at most $K^2|X|$ choices. The last has at most $K|X|$ choices by symmetry of $\lambda A$. Dividing by $|X|^{k-1}$ proves (2). [Petridis's growth inequality](https://arxiv.org/abs/1101.3507)

For a binary-box image $A$, $B=A+\lambda A$ is another binary-box image. Here $|2B|\le K^7|A|$. Indeed the Ruzsa triangle inequality bounds it by $|2A-A|\,|A+2(\lambda A)|/|A|$. The first factor is at most $K^3|A|$ by Plünnecke–Ruzsa. The second is at most $|A+\lambda A|\,|2(\lambda A)-\lambda A|/|A|\le K^4|A|$. The polynomial growth estimate for binary-box images therefore gives, for either $C=A$ or $C=B$ and all integers $h\ge1$,

~~~math
                    \ln |h C|\le\ln |A|+O((1+v)\ln(2h)),\quad v=\ln K.
~~~

Apply (2) to $hA$, using $|hA|\ge|A|$ and $|hA+\lambda(hA)|=|hB|$. This yields $\ln|h A_k|\le\ln|A|+O(k(1+v)\ln(2h))$. [Polynomial growth for images of binary boxes, inequality (1)](../../research/lehmer-mahler-measure/polynomial-growth-and-rectification-of-binary-subset-sums.md)

For $\lambda=x^n$ let $S_l$ denote the full binary endpoint set at width $l$. For each shift $s=0,\ldots,n-1$, take those sites in $[0,4n)$ whose residues modulo $n$ belong to $J+s$. Its digits through $h$ have at most $|hA_5|$ endpoints, by translation and clipping. These $n$ masks cover every site precisely $m$ times. A lexicographically least representative of a digit sum restricts to a least representative at its own partial sum on each mask. Take one such representative uniformly per endpoint of $hS_{4n}$. The entropy chain rule summed over the masks consequently gives

~~~math
      \ln|h S_{4n}|\le\eta^{-1}\ln|h A_5|
          \le \eta^{-1}\ln|A|+O_{\eta_0}((1+v)\ln(2h)).                  \tag{3}
~~~

Indeed each restricted entropy is at least the sum of the full-word sequential conditional entropies over its sites. This also gives $\ln |S_{(k-1)n}|\le\eta^{-1}\ln |A_k|$ for every $k\ge2$, in the field or at any nonzero algebraic source.

## Recovering a unit at the supplied prime

It suffices to work on a subsequence where $F(v)v/m$ stays bounded. Then $(1+v)\ln n=o(Q)$, by splitting at $v=\sqrt n$ and using $F(\sqrt n)\gg\ln n$. Set $L=\lceil300Q\rceil$ and $b=\lfloor\exp(cQ/(1+v))\rfloor$ for sufficiently small fixed $c=c(\epsilon,\eta_0)>0$. In particular $b$ exceeds every fixed power of $n$. The deficit hypothesis and (3) at $h=L^2b$ give $|(L^2b)S_{4n}|\le p^{1-\epsilon/2}$ for all large primes.

The Fourier rectification argument now supplies a nonzero $\xi$ for which the centered lifts $z_i=[\xi x^i]_p$ satisfy $b\sum_{i<4n}|z_i|\le p/50$. For completeness, put $U=b S_{4n}$. Some $j\le L$ has $|(j+1)U|\le1.01|jU|$. Otherwise growth from $U$ through $(L+1)U$ exceeds $p$. With $E=jU$, $|LE|\le p/2$, so Parseval on the $L$-fold convolution of uniform measure on $E$ gives a nonzero Fourier coefficient of that measure of magnitude greater than $1/2$. The translates $E+u$ and $E$ differ by at most $0.02|E|$ points for every $u\in U$. Hence every $[\xi u]_p$ has absolute value at most $p/100$. Every partial sum of a digit word remains in $U$, so its centered lifts add as integers. Taking the maximal digits on positive and on negative $z_i$ separately proves the bound. [Fourier rectification and recovery of the recurrence](../../research/lehmer-mahler-measure/an-all-prime-inverse-for-binary-power-supports-with-growing-doubling.md#recovering-the-recurrence)

Pigeonhole digits through $b$ in $\lceil Q/\ln(b+1)\rceil+1$ consecutive sites. Each translate of the resulting signed relation annihilates the integer sequence inside its window, since its value is zero modulo $p$ and has absolute value below $p$. Trim the relation, extend the sequence by its recurrence, and let $D$ be its primitive minimal annihilator of degree $r=O_{\epsilon,\eta_0}(1+v)$. As its recurrence holds on the first $r+1$ terms, $D(x)=0$ modulo $p$. The Hankel determinant estimate (4) in the cited recurrence proof gives $M(D)^{4n-2r+1}\le p(25b)^{-r}$. Select a primitive irreducible factor $P$ of $D$ vanishing at $x$. Its degree $d$ and log measure $H$ satisfy

~~~math
                    d=O_{\epsilon,\eta_0}(1+v),\qquad
                    H\le Q/(4n-2r+1).
~~~

The last bound makes $M(P)<2$, so $P$ is a unit polynomial up to sign. A cyclotomic factor marking an element of order $t\ge n$ has degree at least $\varphi(t)\gg n/\ln\ln n$, whereas $r\ln n=o(n)$. Thus a root $\alpha$ of $P$ is nontorsion. For any signed binary difference of width $2n$, a nonzero norm at $\alpha$ has logarithm at most $d\ln(2n)+2nH\le(1/2+o(1))Q$. It cannot vanish under reduction at $x$. All signed equality partitions through width $2n$ therefore coincide, as do the mask counts and $v$.

Let $I(H)>0$ be the increasing native lower bound per digit for the negative logarithm of the largest fair endpoint atom, with $I(H)/H\to1$ at zero. Apply the last observation after (3) at the native root, then (2), and let $k\to\infty$. This gives $m I(H)\le2v$. Hence $H\to0$, the degree $d\to\infty$ by bounded-degree finiteness, and $v\to\infty$. The native embedding-box bound $\ln|S_n(\alpha)|\le nH+d\ln(2+4n)$ gives $\ln|S_n(x)|=o(n)$ and $s=\ln|A|/m\to0$. [Native atom bound](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Embedding-box estimate](../2026-12-12/the-dobrowolski-constant-in-long-ordinary-words-at-every-prime.md#choosing-reductions-at-the-degree-scale)

## The coefficient per retained site

Fix the source and mask for this step. At every sufficiently small $H\le\tau$ there are dictionaries of distinct native binary endpoints at widths $N\to\infty$ with log count at least $NH(1-Ce^{-c/\tau})-o(N)$ and weight at most $NH/\tau+o(N)$. The construction allows an arbitrarily small error in the rate and occupancy before taking the limit. Replace each word by a minimum-weight representative of its endpoint, breaking ties lexicographically. The weight bound persists. Each restriction is determined by its partial endpoint, since a lower-weight or lexicographically earlier local representative would improve the full one. [Sparse dictionary construction](../2026-12-09/what-one-binary-doubling-gains-from-sparse-words-on-longer-intervals.md#a-sparse-dictionary-for-the-whole-polynomial)

Choose a uniform dictionary word and independently shift it by a uniform $s_0\in\{0,\ldots,n-1\}$, padding with zeros. Keep only sites congruent to $J$ modulo $n$. Conditional on the shift the retained endpoint determines the restricted original word by the preceding minimality, with the common nonzero translation factor removed. Averaging over shifts and applying the entropy chain rule to the restrictions gives retained endpoint entropy at least $\eta$ times the dictionary entropy, conditional on the shift. In the resulting $k=\lceil N/n\rceil+1$ blocks, the mean of the occupation probabilities at any specified residue $j\in J$, averaged over blocks and the shift, is at most $H/\tau+o(1)$. Indeed, summing over shifts and blocks counts each original occupied site once for that residue.

The common-padding entropy bound on these blocks is $\ln |A|+(k-1)v+k(H/\tau+o(1))\ln |A|$. To see this, given the retained words choose in each block an independent uniform endpoint $U_i$ on its unoccupied allowed sites. Put $A_i^-=U_i$ and $A_i^+=U_i+$ the occupied sum. Record $A_0^-$, $A_{k-1}^+$ and the $k-1$ values $A_i^+-\alpha^n A_{i+1}^-$. Their weighted telescoping determines the retained endpoint. Given the words, the records recover every $U_i$. Thus their entropy is at least the retained endpoint entropy plus the sum of the expected log counts on the unused masks. By the entropy chain rule on the uniform least representatives of $A$, this sum is at least $k(1-H/\tau-o(1))\ln|A|$. The record entropy is at most $2\ln|A|+(k-1)(\ln|A|+v)$, using symmetry. These bounds hold on averaging conditional on the shift.

Divide by $k$ and let $N\to\infty$ at the fixed source. It follows that

~~~math
                       v\ge mH(1-Ce^{-c/\tau}-s/\tau).
~~~

Along the sequence take $\tau=\sqrt{\max(H,s)}$. Thus $v/m\ge(1-o(1))H$. As $d\le C_{\epsilon,\eta_0}(1+v)$, eventual monotonicity gives $F(d)\le(1+o(1))F(v)$. The definition of $\mathcal D$ proves (1).

To see sharpness for the full mask when $\mathcal D<\infty$, choose units with $d\to\infty$ and $F(d)H\to\mathcal D$ and their degree-scale reducing primes $Q=d(\ln d)^4+O(1)$ with order greater than $2n^2$. The native support bound gives $\ln Y_n/n\le H+o(1/F(n))$. Hence the fixed deficit holds. Block concatenation gives $v\le\ln Y_n$, and $F(v)\le(1+o(1))F(n)\sim F(d)$. These inequalities and (1) give equality in the limit. The general growth problem still asks for a fixed positive rate and permits masks whose measured gains exceed the threshold. [Degree-scale primes](../2026-12-12/the-dobrowolski-constant-in-long-ordinary-words-at-every-prime.md#choosing-reductions-at-the-degree-scale)

## Masks of arbitrary size

In (3) the error is $O(\eta^{-1}(1+v)\ln(2h))$ with an absolute constant before $\eta^{-1}$. By the fixed normalized deficit, $|A|\le p^{1-\epsilon}<p/2$ at all large primes. Each nonempty mask has $|A|\ge2$. Cauchy–Davenport gives $v\ge\ln(3/2)$. It suffices for (4) to consider sequences with $F(n)v/m$ bounded. Put $U=(1+v)/\eta$. Then $U=O(n/F(n))$ uniformly in the masks. Choose $b=\lfloor\exp(c_\epsilon Q/U)\rfloor$. Since $U\ln n=o(Q)$, all the estimates in the rectification and Hankel argument go through, giving $d=O_\epsilon(U)$, $d\ln n=o(n)$ and the same exact transfer through $2n$. In particular the source is a nontorsion unit at the stated orders. The bound $mI(H)\le2v$ gives $H\to0$ and $d\to\infty$. Now $F(d)\le F(n)$ eventually, so the definition of $\mathcal D$ gives (4). If $s=\ln |A|/m\to0$, the sharp common-padding proof applies verbatim and replaces $\mathcal D/2$ by $\mathcal D$.

Finally assume $\eta F(n)/\ln n\to\infty$. To recover (1), work on a subsequence with $F(v)v/m$ bounded. Here $\eta^{-1}=O(F(n)/\ln n)$. If $v\le\sqrt n$, this gives $U=o(n/F(n))$. If $v>\sqrt n$, use $F(v)\gg F(n)$ to get $U=O(n/F(n))$ again. Thus the same marked factor satisfies $d=O_\epsilon(n/F(n))$ and $H=O(1/F(n))$. The embedding estimate yields
~~~math
               s\le\frac{nH+d\ln(2+4n)}{m}
                         =O_\epsilon\left(\frac{\ln n}{\eta F(n)}\right)=o(1),
~~~
where the constant can also depend on the bound along the subsequence. By (4) and $\mathcal D\ge9/4$, $v\gg m/F(n)=n^{1-o(1)}$, while $v\le m\ln2$. Hence $F(v)\sim F(n)$, and the preceding coefficient-one result proves (1).

## Allowing every order

Keep the mask density and normalized deficit hypotheses and now allow arbitrary multiplicative order $t$. The conclusion (1) still holds along any sequence with $\varphi(t)/(1+v)\to\infty$. Until the cyclotomic exclusion the construction of $P$ used no order assumption. A cyclotomic factor would give $\varphi(t)\le d\ll_{\epsilon,\eta_0}1+v$, and the displayed hypothesis excludes it. All subsequent steps apply.

In particular, at every sufficiently large prime and every order, the same fixed deficit and density imply

~~~math
        1+v\gg_{\epsilon,\eta_0}
                    \min\left\{\varphi(t),\frac{m}{F(v+2)}\right\}.
~~~

Otherwise there would be a sequence with $\varphi(t)/(1+v)\to\infty$ and $(1+v)F(v+2)/m\to0$, contradicting (1) and $\mathcal D\ge9/4$.
