# The dimension at the first relation in a shorter window

For the [marked triple](a-pointwise-ratio-for-random-subsets-of-available-positions.md#a-test-with-integer-counts), we can use the dimension at a lattice threshold tending to zero. We also allow the window choosing this threshold to approach the full width. The argument keeps track of the directions lost when moving from one window to the next.

## A bound from the first covered width

Take a prime $2^{n-1}<p<2^n$ and $x$ of order at least $n$ modulo $p$. Set $\delta=j/n$ for an integer $1\le j\le n$. In each of three independent experiments take a uniform $j$-set of available positions in $[0,n)$, then retain each available position with probability $1/2$. Condition on agreement of the sums of the powers of $x$ at the retained positions. Let $B_j$ be the probability that all three independently chosen uniform marks on the respective available sets are unused.

At width $h$ let $\Lambda_h$ be the integer relations on $1,x,\ldots,x^{h-1}$ modulo $p$. Use the greatest-rank minimizer $L_h(t)$ for

~~~math
       C_h(t)=\min_{L\subseteq\Lambda_h}
           \big((h-\mathop{\rm rank} L)t+\ln\det L\big),\qquad
       d_h(t)=h-\mathop{\rm rank}L_h(t).
~~~

Use Euclidean covolume in the span and determinant one in rank zero. A position is active when some vector of the minimizing lattice is nonzero there. Define two thresholds

~~~math
 \begin{aligned}
      s_h&=\min\{t\ge0:L_h(t)\ne0\},
      \\ u_h&=\min\{t\ge0:\text{all positions are active in } L_h(t)\}.
 \end{aligned}
~~~

In particular $s_h$ is the least $\ln\det L/\mathop{\rm rank}L$ among positive-rank sublattices of $\Lambda_h$. Both minima are attained by discreteness, the finite number of possible ranks and the greatest-rank convention at a tie. They are positive since an integer lattice of determinant one is a coordinate lattice by the sum of squares of its maximal minors, and no coordinate vector lies in $\Lambda_h$. One always has

~~~math
                  s_h\le u_h\le s_{\lfloor h/2\rfloor}\qquad(h\ge2).
~~~

Indeed the first nonzero minimizer uses both endpoints. Otherwise translating it towards the unused end gives a sublattice of the same minimizer, contradicting the extreme active position at the opposite end. All translated copies fitting inside the longer interval are in its minimizer by [isometric inclusion](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#what-deleting-one-coordinate-costs). Their endpoints cover that longer interval if the shorter length is at most half its width. The same inclusion gives nesting as $t$ increases.

**Theorem.** There are absolute $c,\delta_0>0$ and $K\ge1$ such that for all sufficiently large $n$ and $1\le j\le\delta_0 n$, the following holds. Put

~~~math
       R=\max\left\{
          \frac{\delta}{\max(\delta,u_n)}d_n(u_n),\,
          \max_{Kj\le a\le \lfloor n/2\rfloor}
                            \frac an\, d_n(u_{n-a})
          \right\},
~~~

where $a$ runs through integers. Then

~~~math
       \boxed{\displaystyle
              B_j\ge\min\left(\frac13,\frac18+c\frac Rj\right).}       \tag{1}
~~~

If $B_j\le1/3$ then uniformly over these $a$ and also for $a=0$,

~~~math
         u_{n-a}\ll\delta\ln(e/\delta),\qquad
         d_{n-a}(u_{n-a})\ll j .
~~~

The first term of $R$ uses the full width. Its weight is at least a constant times $1/\ln(e/\delta)$ under $B_j\le1/3$. It has weight one when $u_n\le\delta$. If the minimizer at the first nonzero threshold $s_n$ is active at every position, then $u_n=s_n$.

Taking $a=\lfloor n/2\rfloor$ in (1) allows $R$ to be replaced by $d_n(s_{\lfloor n/4\rfloor})$ with a change of absolute constant. Indeed $u_{\lceil n/2\rceil}\le s_{\lfloor n/4\rfloor}$ by the same coverage argument. More generally one can use $s_h$ at any width $h$ whose active positions at that threshold cover a width $n-a$ after taking the shifts fitting in $[0,n-a)$. This follows from $u_{n-a}\le s_h$. In particular for $h\le n-a$ it suffices that consecutive active indices differ by at most $n-a-h+1$.

A uniform positive lower bound on $R/j$ for small marked probabilities at one fixed small density would force exponential growth by the [finite excess estimate](how-any-fixed-excess-of-unused-marks-forces-exponential-growth.md#the-finite-inequality). This lower bound is still missing.

## The leverage bound from translated subintervals

Suppose $B_j\le1/3$. We use two [arithmetic estimates at small marked probability](a-lower-bound-for-the-marked-triple-from-the-individual-positions.md#forcing-many-directions-at-the-original-prime). For all sufficiently small $\delta$ and large $n$, writing $S$ for the log size of the full set of subset sums and $b$ for the largest number of positions on which all subset sums are distinct, we have

~~~math
                        S\ll j\ln(e/\delta),\qquad b\ll j.            \tag{2}
~~~

The dissociated set bound there is first stated for an initial interval of a fixed positive fraction of the width. Partition into a bounded number of translates of subintervals of that interval to get (2), using that multiplication by $x$ is invertible.

Take $w=n-a$ and $t=u_w$, allowing $a=0$. Use $\Pi_h$ for projection off the real span of $L_h(t)$, writing $d_h=d_h(t)$ at this common threshold. By the [binary lattice comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md), we have $C_h(\ln\sqrt2)\le48S$ at every $h\le n$. For $h=\lfloor w/2\rfloor\ge\lfloor n/4\rfloor$ we have $48S<h\ln\sqrt 2$ by (2) at small $\delta$. Thus $s_h<\ln\sqrt2$ and $h s_h=C_h(s_h)\le48S$ by comparison with the zero lattice at the tie. This proves the stated bound on $t$. In particular $t<\ln\sqrt 2$ for small $\delta$. Since every coordinate at width $w$ is active, the [active coordinate estimate (4)](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#what-deleting-one-coordinate-costs) gives

~~~math
                d_w\ln\frac1{1-e^{-2t}}
                       \le 2\ln\det L_w(t)\le96S .
~~~

Thus $d_w\ll j$. Each width $h\ge w$ through $n$ is fully active by inclusion of translated copies. Its codimension is at most $d_w$ by the following argument. In growing the width by one, keep all old rows and translate one row hitting the last position to hit the new last position. The new row is independent of the old span.

At $a=0$, the same active coordinate estimate gives $`\max_i\|\Pi_n e_i\|^2\le 1-e^{-2t}\le2u_n`$. For $Kj\le a\le\lfloor n/2\rfloor$ we claim

~~~math
                       \max_{i\lt n}\|\Pi_n e_i\|^2\ll j/a .             \tag{3}
~~~

Let $m=\lfloor a/2\rfloor$. If $m\le i\le n-1-m$ then at least $m+1$ translates of $[0,w)$ inside $[0,n)$ contain $i$. Each gives an upper bound on $`\|\Pi_n e_i\|^2`$ by the corresponding diagonal entry in the smaller projection $\Pi_w$, by inclusion. These entries use distinct indices, so their sum is at most the trace $d_w$. Averaging proves (3) in the interior.

For the ends we prove a bound on either endpoint at width $W=w+m$. Every remaining $i$ is such an endpoint of a translate of this interval inside $[0,n)$. Take $K\ge4$ in the theorem to ensure $m\ge a/3$.

## Paying only for the directions lost at a cut

Take the right endpoint and put $`\lambda=\|\Pi_W e_{W-1}\|^2`$. Assume $\lambda>0$ and set $q=\lambda/64$. On the last $m$ sites of $[0,W)$ make a random mask $F$ by independent availability with probability $q$. Use independent fair bits on the mask and zero elsewhere to give a binary vector $X$ with sum $Y$ against the powers modulo $p$.

Reveal the last $m$ digits from right to left. At remaining width $h=W,W-1,\ldots,w+1$, supply the projection $Q_h=\Pi_h X_{[0,h)}$ before revealing the digit at $h-1$. By inclusion, $`\lambda_h=\|\Pi_h e_{h-1}\|^2\ge\lambda`$. The scalar product of the remaining word with $\Pi_h e_{h-1}$ is known from $Q_h$. Conditional on availability of the endpoint its bit contributes either zero or $\lambda_h$. Subtract the conditional means given $F$ of the other terms. Their total variance averaged over the mask is at most $q\lambda_h/4$, since the squares of all the coefficients sum to $\lambda_h$. The midpoint rule has error probability at most $q/\lambda_h\le1/64$ by Chebyshev. Since the bit is fair on availability and independent of the previous digits given the mask, the entropy bound by the binary error indicator gives

~~~math
       I(X_{h-1};Q_h\mid F,\text{previous digits})
             \ge q(\ln2-h_2(1/64))\ge q/2 ,
~~~

where $h_2$ is binary entropy in nats.

We bound the cost of supplying these projections given $F,Y$, all previously supplied projections and all previously revealed digits. For each such step sample two conditionally independent copies of the remaining word given these data. The conditional entropy of $Q_h$ is at most the unconditional entropy of the projected difference, by revealing the copy and then removing the conditioning after subtraction. The projected difference belongs to $\Gamma_h=\Pi_h\Lambda_h$ because the two remaining words have equal sum. This lattice is weakly stable, meaning that every sublattice has determinant at least one. Indeed, lifting a sublattice of rank $r$ and including $L_h(t)$ gives determinant at least $e^{rt}\det L_h(t)$ by minimality, and $t\ge0$.

For the first projection the difference lies in a space of dimension $d_W$. At the step from $h$ to $h-1$ the two copies agree in their just revealed last digit and in $Q_h$. Their difference before projection at width $h-1$, padded by zero, therefore lies in

~~~math
       (\mathop{\rm span}L_h(t))\cap\{z_{h-1}=0\}.
~~~

This space has dimension $\mathop{\rm rank}L_h(t)-1$ because the endpoint is active. It contains the padded span of $L_{h-1}(t)$ by inclusion. Consequently the projected difference lies in a fixed subspace of dimension at most

~~~math
       \mathop{\rm rank}L_h(t)-1-\mathop{\rm rank}L_{h-1}(t)
                      =d_{h-1}-d_h .
~~~

The total of these dimension bounds, including the first one, is at most $d_w$.

For a projected difference $Z$ at width $h$ in one of the indicated subspaces $D$ of dimension $r$, we have $`\mathbb E\|Z\|^2\le 2qr`$. Indeed projection onto $D$ alone gives $Z$ since $D$ lies in the image of $\Pi_h$. Each copy separately has unconditional covariance at most $(q/2)\mathrm{Id}$, and their means cancel. Apply $`\|u-v\|^2\le2\|u\|^2+2\|v\|^2`$ to the centered projections. Comparison with probability proportional to $`\exp(-\|z\|^2)`$ on $\Gamma_h\cap D$ gives

~~~math
        \mathsf H(Z)\le \mathbb E\|Z\|^2+
                   \ln\sum_{\gamma\in\Gamma_h\cap D} e^{-\|\gamma\|^2}
                    \ll r
~~~

by the [weakly stable Gaussian estimate (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice). Thus all the projections together cost $O(d_w)$.

Start with entropy of $Y$ given the mask. Each projection increases the entropy of the collected observations given the mask and previous digits by its conditional cost. Conditioning on the next digit decreases that entropy by at least $q/2$ since the observations include $Q_h$. Nonnegativity of the final entropy gives

~~~math
                       mq/2\le \mathsf H(Y\mid F)+O(d_w).
~~~

For each mask take the lexicographically first available word for each sum. The resulting family has VC dimension at most $b$, since shattering positions with two equal subset sums would allow a lexicographically earlier replacement on those positions alone. By Sauer–Shelah the number of sums is at most

~~~math
                 \sum_{k\le b}\binom{|F|}k\le8^b(1+1/8)^{|F|}.
~~~

Hence $\mathsf H(Y\mid F)\le b\ln8+qm/8$, giving $m\lambda\ll b+d_w\ll j$. For the left endpoint put the mask on the first $m$ sites, reveal from left to right and reindex after each cut. Dividing by a power of $x$ preserves equality of the remaining sums. The identical dimension calculation uses activity of the left endpoint. This proves (3).

## Transferring the leverage bound to the marked triple

Set $\rho=\max(\delta,u_n)$ at $a=0$ and $\rho=j/a$ otherwise. Put $d=d_n(t)$ and $v_i=\Pi_n e_i$. Then $\delta\le\rho\le1/K$ for sufficiently small $\delta_0$, the $v_i$ resolve the identity in the projection space and $`\max_i\|v_i\|^2\ll\rho`$. Write $P$ for the law of the individual sum in the marked experiment, $\pi=P^3/\sum_y P(y)^3$ for the common sum law, and

~~~math
                \mathcal E=\sum_{i\lt n}\|\tau_{x^i}\sqrt\pi-\sqrt\pi\|_2^2
~~~

for the translation energy with counting measure. The [insertion estimate (2)](the-dimension-cost-in-the-marked-triple-without-a-logarithmic-loss.md#inserting-one-site-in-the-entropy-chain-rule) gives $D(\pi\Vert P)\ll\delta\mathcal E$.

We record the changes of scale in the [entropy bounds (6) and (7)](the-dimension-cost-in-the-marked-triple-without-a-logarithmic-loss.md#volume-of-the-smoothed-common-sum). Assume $d>0$. Project the individual binary word and subtract its original mean. Call the result $X'$ when the underlying law is tilted by $\pi(y)/P(y)$ at sum $y$. Use independent Gaussian noise $G$ of covariance $`\rho\,\mathrm{Id}`$. The same volume estimate gives

~~~math
       \mathsf h((X'+G)\bmod\Gamma_n)
                \le(d/2)\ln\rho+O(d)+O(D(\pi\Vert P)) .
~~~

Indeed, before tilting, the upper bound for the log moment generating function at $u$, with $b_i=\langle u,v_i\rangle$, is

~~~math
      \frac{\rho}2\|u\|^2+
      \frac{\delta}2\sum_i(e^{b_i}-1-b_i)
         \le\frac{\rho}2\|u\|^2+\rho\sum_i(\cosh b_i-1).
~~~

Thus the volume argument applies throughout with parameter $\rho$.

Independently offer each position with probability $z=A\rho\le1/2$ for a constant $A\ge1$. Denote the offered set by $J$ and the projected sum on a fresh fair subset of $J$ by $T$. The [fresh mask estimate (7)](the-dimension-cost-in-the-marked-triple-without-a-logarithmic-loss.md#many-fresh-bits-on-a-revealed-mask) gives

~~~math
       \mathsf h((T+G)\bmod\Gamma_n\mid J)\ge(d/2)\ln z-O(d).
~~~

The unwrapped estimate uses only $`\max_i\|v_i\|^2\ll\rho`$ and the resolution of the identity. The lattice loss remains $O(d)$ at threshold $t\ge0$. Indeed, after conditional centering the subgaussian variance bound is $\rho+1/4\le3/4$ in each unit direction. The probability of nearest lattice point $\gamma$ is at most $`\exp(-\|\gamma\|^2/10)`$, giving entropy at most $`2\ln\sum_{\gamma\in\Gamma_n}\exp(-\|\gamma\|^2/20)\ll d`$ by weak stability. The constants here are independent of $A$.

Adding $T$ given $J$ increases the first entropy by at most $O(z\mathcal E)$ by the [one-bit comparison and projection](the-dimension-cost-in-the-marked-triple-without-a-logarithmic-loss.md#the-dimension-bound), and the resulting entropy is at least the second by independent addition. Hence

~~~math
                 (d/2)\ln A\le C_1d+C_2(z+\delta)\mathcal E .
~~~

Fix $A$ with $\ln A>2C_1+2$, then $K\ge\max(4,2A)$ and $\delta_0$ small enough that $Kj\le\lfloor n/2\rfloor$ and $u_n\le1/K$ under $B_j\le1/3$. This gives $\mathcal E\gg d/\rho$ at every indicated $a$, trivially also for $d=0$. Maximizing and applying the [drift estimate (3)](a-lower-bound-for-the-marked-triple-from-the-individual-positions.md#a-drift-inequality-by-toggling-one-position) yields

~~~math
             B_j-\tfrac18\ge c_3\mathcal E/n-C_4/j
                                \ge (c_5 R-C_4)/j .
~~~

Since $u_{\lceil n/2\rceil}<9$, nesting gives $R\ge(\lfloor n/2\rfloor/n)d_n(9)$. The [degree estimate](a-lower-bound-for-the-marked-triple-from-the-individual-positions.md#the-degree-of-the-factor-in-this-projection) gives $\ln d_n(9)\gg\delta^{-1/3}\ln(1/\delta)$ under $B_j\le1/3$. Decreasing $\delta_0$ absorbs the constant $C_4$, proving (1).
