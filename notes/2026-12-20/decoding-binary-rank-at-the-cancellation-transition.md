# Decoding binary rank at the cancellation transition

There is a strict bound on a return ratio if enough parities of centered residues survive deletion of a small fraction of labels. We allow **any fixed bound** on the total squared energy per label. The estimate depends on that bound. In the [earlier parity test for disjoint lists](a-strict-drop-from-every-stable-projection-at-the-original-width.md#a-parity-test-directly-on-the-prime-cycle), the corresponding hypothesis was vanishing energy per site.

The proof uses the exact invertibility of doubling in the prime cycle. Starting with a frequency at which the characteristic function is near one, double it and add a sparse random sum of frequencies. The parity of a suitably chosen integer representative of each new phase reveals a binary linear measurement of the selected summands. The information gained per selected summand can be made larger than its energy cost.

## The finite bound

Let $p$ be an odd prime and let $g_e$ be residues modulo $p$ indexed by a nonempty finite set $\mathcal E$. Repeated labels are allowed. Assume

~~~math
       W(\xi)=\frac1{|\mathcal E|}\sum_{e\in\mathcal E}
                  \cos(2\pi\xi g_e/p)\ \ge 0\qquad(\xi\bmod p).
~~~

Let $D_j=p^{-1}\sum_\xi W(\xi)^j$ for $j\ge1$, put $D_0=1$, and set $w_j=D_j/D_{j-1}$. Write $[v]_p$ for the representative in $(-p/2,p/2)$.

For any finite list of frequencies $`a_i`$ put $`B_{ie}=[a_i g_e]_p`$ and $`b_{ie}=B_{ie}/p`$. Suppose $C\ge1$, $0<\delta\le1/2$, and

~~~math
     \frac1{|\mathcal E|}\sum_e\sum_i b_{ie}^2\le C,\qquad
     \min_{|J|\ge(1-\delta)|\mathcal E|}
             \mathop{\mathrm{rank}}_{\mathbb F_2}(B_{ie}:e\in J)\ge R,    \tag{1}
~~~

where the rank uses all rows and $R$ is a positive integer.

**Theorem.** If $R\ge10^6 C$, then for every integer $j\ge1$,

~~~math
        \boxed{\displaystyle
         1-w_j\ge\delta^{12}\exp\big(-9000 C(1+j/R)\big).}             \tag{2}
~~~

**Stronger dependence on energy.** For $R\ge10^7 C$ there is also a bound

~~~math
       \boxed{\displaystyle
          1-w_j\ge\delta^{12}\exp\big(-10^5(1+Cj/R)\big).}          \tag{2a}
~~~

This allows $C$ to grow if there are proportionally more independent tests. For instance, at fixed $\delta$ it gives a uniform positive bound even for $C\to\infty$ provided $R\gg C j$ and $j\to\infty$.

In particular for bounded $C$, fixed $\delta>0$ and $R$ at least a fixed positive fraction of $j\to\infty$, the bound is positive uniformly in $p$ and the number of labels or frequencies. The constants are chosen for simplicity.

## Application to windows

Take the [paired windows](an-abel-sum-and-a-tauberian-bound-for-cancellations-in-windows.md#one-series-of-finite-counts) of length $b$ on $m$ positions and use $j=\lceil m/b\rceil$. The labels in (1) are

~~~math
  g_{y,u,v}=x^{(y+u)\bmod m}-x^{(y+v)\bmod m},
       \qquad 0\le y\lt m,\qquad 0\le u,v\lt b .
~~~

Indeed $W$ is the average of the squared moduli of the window means. The conditional probability $C_b$ that the first pair cancels is $1/(b w_j)$. Thus (2) gives $b C_b\ge1+\delta^{12}\exp(-9000 C(1+j/R))$.

If uniform growth fails, take the [tuned units and primes](the-sharp-covering-threshold-for-one-pair-per-window.md#tuning-the-measure-and-passing-to-primes) with target log measure $1/b$ as $b\to\infty$. The primes can be arbitrarily large at each $b$. At such inputs $b C_b\to1$ by the [cancellation law (5)](an-abel-sum-and-a-tauberian-bound-for-cancellations-in-windows.md#the-cancellation-probability-at-every-length), taking $m$ sufficiently large. Hence for every fixed $C,\delta$ as in (1), **every** frequency list with the energy bound there loses all but $o(j)$ of its rank after a suitable deletion of at most $\delta|\mathcal E|$ columns. For fixed $C$ one can make the deleted fraction tend to zero by diagonal selection.

For example, it would suffice for uniform growth to establish (1) with fixed $C,\delta,c>0$ and $R\ge cj$ for an unbounded sequence of lengths $b$ at every sufficiently large eligible input depending on $b$ for which $b C_b\le1+1/10$. The existence of such lists remains open.

## Entropy of the perturbed frequency

Use natural logarithms for entropy $\mathsf H$, and write $h(u)=-u\ln u-(1-u)\ln(1-u)$, with the usual convention at the endpoints. Abbreviate $N=|\mathcal E|$. It is useful to allow $L\ge2$ to be specified independently of $C$. For (2) take $L=2C/\delta$. Choose

~~~math
 \begin{aligned}
       h_0&=2^{-12}L^{-1/2},\qquad
                          \rho=2^{-60}L^{-4},
       \\ \theta&=L^{-1}\exp(-4096 C(1+j/R)),\qquad
                \lambda=\rho\theta,\qquad \epsilon=2^{-18}\delta\lambda .
 \end{aligned}
~~~

Suppose $1-w_j\le\epsilon^2$. Under the probability law with weights proportional to $W^{j-1}$ the mean of $1-W$ equals $1-w_j$. Consequently the set

~~~math
           S=\{\xi:W(\xi)\ge1-\epsilon\}
                    \qquad\text{has size at least }(1-\epsilon)pD_{j-1}.
~~~

Indeed the mass of its complement is at most $\epsilon$, and $W^{j-1}\le1$, with the zeroth power interpreted as one. Draw $\xi$ uniformly from $S$ and put $v_e=[\xi g_e]_p/p$. For every realization,

~~~math
             N^{-1}\sum_e v_e^2\le \epsilon/8
~~~

by $1-\cos(2\pi v)\ge8v^2$ on $[-1/2,1/2]$. For (2) discard columns for which either $\sum_i b_{ie}^2>L$ or $\mathbb E v_e^2>\epsilon/(4\delta)$. Each condition discards at most $\delta N/2$ columns by averaging. Fix $R$ linearly independent remaining columns modulo two, with index set $T$. The rest of this proof works for general $L\ge2$ whenever there are $R$ independent columns on which $\sum_i b_{ie}^2\le L$ and $\mathbb E v_e^2\le\epsilon/(4\delta)$, and the total energy per label averaged over all columns is at most $C$. In particular we can select the frequency list after computing $S$ from the original labels.

For each row take a mask bit $M_i$ of mean $\rho$, a fair sign $\sigma_i$, and a bit $d_i$ of mean $\theta$, all independently between variables and rows and independently of $\xi$. Let $M$ denote all mask bits and signs together. Put

~~~math
       z_i=M_i\sigma_i d_i,\qquad U_e=\sum_i z_i b_{ie},\qquad
                      E_U=N^{-1}\sum_e U_e^2 .
~~~

The signs give $\mathbb E E_U\le C\lambda$. Define the event $`G=\{E_U\le2^{-10}\}`$, so $q=\Pr(G^c)\le1024 C\lambda$. Use the new frequency

~~~math
         \eta=\begin{cases}
                   2\xi+\sum_i z_i a_i\pmod p &\text{on }G,
                   \\ \xi &\text{otherwise}.
               \end{cases}
~~~

On $G$ the turns at $\eta$ have representatives $2v_e+U_e$. Since $1-\cos(2\pi t)\le2\pi^2 t^2$ for all real $t$,

~~~math
          1-W(\eta)\le 2\pi^2(\epsilon+2 E_U)<1/2
                                 \qquad\text{on }G .
~~~

Using the definition on $G^c$ as well gives $\mathbb E[-\ln W(\eta)]\le 100C\lambda$. Nonnegativity of relative entropy against the law proportional to $W^{j-1}$ gives

~~~math
        \mathsf H(\eta\mid M)\le\mathsf H(\eta)
                 \le \ln(pD_{j-1})+100j C\lambda .                     \tag{3}
~~~

Conditional on $M$ and all the bits $d=(d_i)_i$, the event $G$ is known and the map from $\xi$ to $\eta$ is bijective on the prime cycle. Therefore $\mathsf H(\eta\mid M,d)=\ln|S|$.

The tests to be decoded are the bits $Y_e=\sum_i z_i B_{ie}\bmod 2$ for $e\in T$. Write $Y$ for this vector. Since $Y$ is determined by $M,d$, its conditional mutual information with $\eta$ satisfies

~~~math
     \mathsf H(Y\mid M)-\mathsf H(Y\mid M,\eta)
       \le \mathsf H(\eta\mid M)-\ln|S|\le 100jC\lambda+2\epsilon .     \tag{4}
~~~

On the other hand,

~~~math
          \mathsf H(Y\mid M)\ge R\rho h(\theta)
                              \ge R\lambda\ln(1/\theta).             \tag{5}
~~~

Indeed fix $R$ independent rows of the matrix restricted to $T$ and additionally reveal the bits $d_i$ outside those rows. For each mask the remaining selected rows are still independent, so $Y$ determines all their unmasked bits, meaning those with $M_i=1$. Average over the mask.

## Recovering the tests from parities

Fix $e\in T$ and call a coefficient large if $|b_{ie}|>h_0$. There are at most $L/h_0^2$ large coefficients. From $M$ choose a center $c_e$ as follows. If exactly one large coefficient has $M_i=1$, take $c_e=\sigma_i b_{ie}/2$. Otherwise take $c_e=0$.

Given $\eta$ and $M$, take the unique integer congruent to $\eta g_e$ in the half-open interval $[p(c_e-1/2),p(c_e+1/2))$. Predict $Y_e$ by the parity of that integer. On $G$ the prediction is correct if

~~~math
                         |2v_e+U_e-c_e|<1/2 .
~~~

Indeed the chosen integer is then $`2[\xi g_e]_p+\sum_i z_i B_{ie}`$. The choice of center allows an individual large term of either sign to be included or omitted without risking a change of representative.

Here are three events, each estimated under the original joint law.

* At least two large coefficients have $M_i=1$ and at least one of them has $d_i=1$. By the union bound over ordered pairs this has probability at most $\lambda\rho (L/h_0^2)^2=2^{-12}\lambda$.
* The modulus of $U_e$ summed over just the small coefficients is at least $1/8$. The fourth moment of that sum is at most $\lambda h_0^2 L+3\lambda^2 L^2$ by independence and symmetry. Thus the probability is at most $4096(\lambda h_0^2 L+3\lambda^2 L^2)\le2^{-11}\lambda$.
* We have $|2v_e|\ge1/8$. The bound used to choose the columns gives probability at most $64\epsilon/\delta=2^{-12}\lambda$.

Outside these events the large terms together differ from $c_e$ by at most $1/4$. Hence the probability of a wrong bit **and** $G$ is at most $\lambda/256$. Revealing the indicator of $G$ and then using at most $R$ bits on $G^c$ gives

~~~math
       \mathsf H(Y\mid M,\eta)
                 \le h(q)+qR\ln2+R h(\lambda/256).                    \tag{6}
~~~

On $G$ use subadditivity for the error bits. For each bit, multiplying the conditional entropy bound by $\Pr(G)$ costs at most $h(\lambda/256)$ by concavity, equivalently by setting the error bit to zero off $G$.

To finish put $A=\ln(1/\theta)=4096 C(1+j/R)+\ln L$. Then $\ln(1/\lambda)=A+60\ln2+4\ln L\le6A$. The estimate $h(u)\le u\ln(e/u)$ yields

~~~math
       R h(\lambda/256)\le 7R\lambda A/256,\qquad
       h(q)\le 7\cdot1024 C\lambda A,\qquad
       qR\ln2\le R\lambda A/4 .
~~~

We used $1024 C\lambda<1/2$ and $A\ge4096 C$. Thus (6) is less than $R\lambda A/2$ since $R\ge10^6 C$. But (4) is also less than $R\lambda A/2$ by $A\ge4096 C j/R$. This contradicts (5).

We have proved $1-w_j>\epsilon^2$. For $L=2C/\delta$ we have $\epsilon^2=2^{-166}\delta^{12} C^{-10}\exp(-8192 C(1+j/R))$. Absorbing the factors $2^{-166} C^{-10}$ into the exponential gives (2).

## Choosing rows when the energy grows

Here is a selection argument for (2a). It works for the ranks of any matrix over a field, with squared costs $0\le b_{ie}^2\le1/4$ satisfying (1). We may exclude in advance any prescribed set of at most $\delta N/2$ columns. Write

~~~math
        K=\lfloor R/(4C)\rfloor,\qquad r=\lceil K/2\rceil,\qquad
                      L=13/\delta .
~~~

We can select $K$ rows of total cost at most $N$ and $r$ columns outside the exclusion on which the restricted matrix has rank $r$ and each column has cost at most $L$ on the selected rows.

First remove from consideration columns of original cost greater than $4C/\delta$. This loses at most $\delta N/4$ columns. Choose rows in order, requiring each to have cost at most $4CN/R$ on **all** columns. Their cumulative cost stays at most $N$. At each step temporarily set aside any columns on which the cumulative cost already exceeds $4/\delta$, losing at most $\delta N/4$ columns. Thus (1) holds with rank at least $R$ on the remaining columns. After $l<K$ rows have been chosen, at least $R-l$ rows would increase their rank on these columns. Fewer than $R/4$ rows violate the cost requirement. Choose a new row uniformly among all qualifying choices, of which there are at least $R/2$.

At the same step pick a pivot column among the remaining columns to extend the earlier $l$ pivot columns to $l+1$ independent columns on the chosen rows. Indeed there is a linear functional of the $l+1$ entries vanishing on every old pivot column and having coefficient one on the new row, by the invertibility of the earlier pivot matrix. This functional cannot vanish on every remaining column, since the new row increased the row rank there. The old pivot columns stay recorded even when later set aside.

At its choice the pivot has cost at most $4/\delta+1/4$, using $|b_{ie}|\le1/2$. Its expected additional cost, conditional on the history to that point, is at most $K(2/R)(4C/\delta)\le2/\delta$. This follows by the upper bound $2/R$ on every later row selection probability given the past. Thus a pivot has probability at most $1/4$ of gaining more than $8/\delta$ in cost. Some outcome has at least $r$ pivots of final cost at most $L$. They remain independent on the selected rows. This proves the selection claim for costs bounded individually by $1/4$, as here.

Use the entropy proof with $C$ replaced by $1$, $R$ replaced by $r$, and $L=13/\delta$. Here $r\ge R/(9C)\ge10^6$. Suppose $1-w_j\le\epsilon^2$ for the new choice of parameters and form $S$ as before. Exclude the columns with $\mathbb E v_e^2>\epsilon/(4\delta)$ before the selection. The resulting rows and pivots meet all requirements in that proof. The same contradiction gives

~~~math
        1-w_j> 2^{-156}13^{-10}\delta^{12}
                           \exp(-8192(1+j/r)),
~~~

which implies (2a).

## An interior recurrence at every bounded multiple of reciprocal log measure

Let $\beta$ range through nontorsion algebraic units of degree $d$, minimal polynomial $P$ and log Mahler measure $H\to0$. Assume $d\ln(3n)=o(nH)$ and let $S$ now denote the forward shift of a word. Fix $`C_*>0`$ and $0<\gamma<1/2$. A word $t\in[-1/2,1/2]^n$ is a centered character word if $P(S)t$ is integral on all fitting rows. Equivalently its entries modulo one are the turns of an additive character on $1,\beta,\ldots,\beta^{n-1}$, by the monic recurrence and the integral power basis.

**Theorem.** There is a common monic integer multiple $F=P Q$ with unit constant term such that

~~~math
  \deg F=O(d\ln(3d)),\qquad \ln M(Q)=o(H).
~~~

For all sufficiently large inputs every centered character word with

~~~math
                         H\sum_{i\lt n}t_i^2\le C_*
~~~

obeys $F(S)t=0$ over the reals on every row fitting inside $[\gamma n,(1-\gamma)n)$. The same $F$ works for every fixed $\gamma$, with the starting threshold allowed to depend on $\gamma$.

The [earlier agreement result](the-determinant-cost-of-extra-modes-in-a-finite-character.md#agreement-between-separated-intervals) identified the $P$ components of real extensions on sufficiently low-energy pieces. The argument below forces the whole recurrence across the intervening sites. The [Bessel obstruction](a-bessel-lower-bound-from-the-integer-carries-of-a-finite-character.md#a-finite-obstruction-in-every-signature) involves a divisibility condition on the polynomial of the nonzero carries. Here the first nonzero carry already gives large rank, regardless of that divisibility.

### A version of the rank bound on a torus

Take integer column labels $v_e\in\mathbb Z^d$ and use Haar frequency $\xi\in(\mathbb R/\mathbb Z)^d$ with $W(\xi)$ the average of $\cos(2\pi\langle\xi,v_e\rangle)$ over labels. Assume again $W\ge0$ and take Haar moments $D_j$. For real vectors $a_i\in\mathbb R^d$ write

~~~math
        \langle a_i,v_e\rangle=B_{ie}+b_{ie},\qquad
                         B_{ie}\in\mathbb Z,\quad |b_{ie}|\le1/2 .
~~~

Either choice at a tie is allowed. Let $k$ be any fixed prime. Use (1) with these costs and the rank over $\mathbb F_k$. We claim that for $j\to\infty$,

~~~math
           d=o(j),\qquad \delta\text{ fixed},\qquad R\gg Cj
               \quad\Longrightarrow\quad \limsup w_j<1.               \tag{7}
~~~

Here $C\ge1$ may vary. We give the changes to the proof to account for arbitrary $k$ and the continuous frequencies.

Suppose on a subsequence $w_j\to1$. Take $\epsilon=\sqrt{1-w_j}+1/j$ and let $\xi$ be uniform on $`\{W\ge1-\epsilon\}`$, of Haar measure at least $(1-\epsilon)D_{j-1}$. Call the centered turns at $\xi$ now $v'_e$. As before exclude columns with $\mathbb E[(v'_e)^2]>\epsilon/(4\delta)$. Select rows and pivots by the proof of (2a), now over $\mathbb F_k$. Their total cost is at most $N$, and $r\gg j$ independent columns have individual restricted cost at most $L=13/\delta$.

Use exactly the masks and signs above, with $h_0,\rho$ from this $L$ and a small fixed $\theta>0$ to be specified. Take $\eta=k\xi+\sum_i z_i a_i$ modulo one on $G$, and otherwise $\eta=\xi$. On $G$ the analogue of the cosine bound is

~~~math
             1-W(\eta)\le2\pi^2(k^2\epsilon/4+2E_U)<1/2
~~~

eventually, and $\mathbb E E_U\le\lambda$. Thus the entropy upper bound for conditional information is

~~~math
              I(Y;\eta\mid M)\le 100j\lambda+o(j),
                     \qquad Y_e=\sum_i z_i B_{ie}\bmod k
~~~

on the selected columns. Indeed use differential entropy relative to Haar probability in (3) and (4), with $D_{j-1}$ replacing $pD_{j-1}$. Multiplication by $k$ on the torus does not decrease differential entropy because the image density is an average over the preimages, so apply Jensen to $u\ln u$. Translation preserves differential entropy. These entropies are finite since the starting density is bounded and all image densities are bounded by the same constant.

For the decoder fix real representatives of $\xi,\eta$. On $G$ reveal also

~~~math
              w=k\xi+\sum_i z_i a_i-\eta\pmod{k\mathbb Z^d},
~~~

an integer vector modulo $k$, at a cost at most $d\ln k$. For each test find the integer $\ell_e$ such that $\langle\eta,v_e\rangle+\ell_e$ belongs to $[c_e-1/2,c_e+1/2)$ with the earlier center $c_e$. When $|kv'_e+U_e-c_e|<1/2$, this lift equals $kv'_e+U_e$, and therefore

~~~math
                Y_e=\langle w,v_e\rangle-\ell_e\pmod k.
~~~

The same three bounds on error events apply, replacing the last one by $16k^2\epsilon/\delta=o(1)$, which is below $\lambda/4096$ eventually. The selected independent rows still give $\mathsf H(Y\mid M)\ge r\lambda\ln(1/\theta)$, since their selected bits have injective images over $\mathbb F_k$. The cost of a wrong symbol now includes at most $\ln k$ beyond the error bit. Thus

~~~math
       \mathsf H(Y\mid M,\eta)\le d\ln k+\ln2+
          r\big(1024\lambda\ln k+h(\lambda/256)
                                      +(\lambda/256)\ln k\big).
~~~

Combining the bounds and dividing by $r\lambda$ gives

~~~math
           \ln(1/\theta)\le O(1)+\tfrac1{256}\ln(1/\theta)+o(1)
~~~

with the bounded term independent of $\theta$, since $L,k$ are fixed and $j/r$ is bounded. Take $\theta$ sufficiently small before the input limit to get a contradiction. This proves (7).

### Producing a ratio near one

Use the labels $v_e$ given by the first $m$ powers of $\beta$ in its integral power basis, together with $m$ copies of zero. Suppose $m$ is comparable with $n$. Then

~~~math
         W(\xi)=\frac12+\frac1{2m}\sum_{i\lt m}
                           \Re\chi_\xi(\beta^i),\qquad
                   j=2\lceil2mH\rceil,\qquad w_j\longrightarrow1 .    \tag{8}
~~~

Indeed take the symmetric walk with characteristic function $W$, using probability $1/2$ of staying still and otherwise a uniformly chosen power with a fair sign. The return probability $D_j$ is the collision probability for two copies of the walk at time $j/2$. At each embedding $z$ of $\beta$ a reading has modulus at most $j\max(1,|z|^m)$. Subdivide embedding coordinates into intervals of length $1/3$, using both real and imaginary parts of one embedding per complex pair. A box contains at most one reading by the integral norm. Hence $\ln D_j\ge-mH-O(d\ln(3m))$ by Cauchy–Schwarz.

On the other hand $W^{j/2}\le\exp(-2mH(1-W))$ gives $\ln D_{j/2}\le-mH+o(mH)$ by the [critical pressure bound](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement), using supermultiplicativity of the exponential integral. Log convexity gives $w_j\ge(D_j/D_{j/2})^{2/j}\to1$.

### The first mismatch produces a triangular matrix

Choose an integer $`A>10(C_*+1)`$ and put $l=\lfloor n/A\rfloor$. Among $A$ disjoint intervals of length $l$ each word has one with energy at most $1/(10H)$. Use the common $F=P Q$ of the [determinant estimate (2)](the-determinant-cost-of-extra-modes-in-a-finite-character.md#statement) at width $l$. Its energy cutoff is $(1+o(1))/(8H)$ and it has the claimed degree and log measure bounds. Every word agrees on its chosen interval with an exact bilateral real solution of $F$. Write $f=\deg F=o(n)$.

The squared modulus of a value predicted just beyond either end of any such exact segment of length $l$ is bounded by $O(H)$ times the squared norm of the segment. Indeed the [Gram increment bound (8)](the-determinant-cost-of-extra-modes-in-a-finite-character.md#from-a-short-interval-to-the-full-word) applies since the common $F$ there divides $A_0$, giving $r_F(l)\le H_F+O(d\ln(3d)/l)=O(H)$. The squared prediction norm is $e^{2r_F(l)}-1$, by the endpoint projection identity used in that proof.

Suppose the extension first disagrees at index $s$ going to the right or to the left, before agreement has covered the desired interior. In the rightward case we can take $s\le (1-\gamma)n$ with $l$ exact entries immediately to its left. In the leftward case we can take $s\ge\gamma n$ with $l$ exact entries immediately to its right. Put $U_i=(F(S)t)_i$ for $0\le i<n-f$. The first mismatch gives a nonzero integer $U_a$ with $a=s-f$ in the rightward case or $a=s$ in the leftward case, since $P\mid F$ and the end coefficients are units. By the prediction bound and $`\sum_i t_i^2\le C_*/H`$, we have $`|U_a|=O_{C_*}(1)`$. Fix a prime $k$ larger than this bound. On the side of $a$ from which we extended, at least $l-f$ consecutive entries of $U$ adjacent to $a$ vanish.

Set $w=\lfloor\min(l,\gamma n)/4\rfloor$, $m=w+f$ and $u=a-w+1$. For large $n$ all words $`(t_{u+i+e})_{0\le e<m}`$ with $0\le i<w$ fit in the original word. By the monic recurrence each gives a character with a real lift $`a_i`$ on the power basis. Use the labels from (8), choosing $`b_{ie}=t_{u+i+e}`$ at the powers and zero at the zero labels. Thus $`B_{ie}=\langle a_i,v_e\rangle-b_{ie}`$ is integral. For the power columns,

~~~math
        \sum_{h=0}^f F_h B_{i,e+h}=-U_{u+i+e}
                 \quad(0\le i,e\lt w),\qquad F(X)=\sum_{h=0}^f F_h X^h .
~~~

The matrix on the right has nonzero anti-diagonal modulo $k$ and vanishes strictly on one side of that anti-diagonal. Hence the original matrix has rank $w$ over $\mathbb F_k$. Deleting up to $1/16$ of the $2m$ columns leaves rank at least $w/2$ since $f=o(w)$. Meanwhile the average total cost per column is at most $`wC_* /(2mH)`$. Take $`C=1+C_*/H`$, $\delta=1/16$ and $R=\lfloor w/2\rfloor$ in (7). Then $R\gg Cj$ and $d=o(j)$, contradicting (8). This proves the interior recurrence assertion.

### How much of each end can be exceptional

In fact the same $F$ suffices after omitting at most

~~~math
                     O_{C_*}\left(\frac{d\ln(3d/H)}H\right)
~~~

sites at either end. To see this, use the exact real extension just obtained on the central half of the word. If a mismatch to this extension could lie at distance $l'$ from the nearer end with $l'H/(d\ln(3d/H))\to\infty$, take the closest such mismatch to the central half on its side. Its distance $u$ from the nearer end is at least $l'$. Here distances count sites including the one in question. We have $d\ln(3u)=o(uH)$ by writing $\ln(3u)=\ln(3d/H)+\ln(uH/d)$. Apply the interior theorem with $\gamma=1/4$ to the length-$`2u`$ segment from that end. It gives an exact bilateral extension agreeing at the mismatch and on a string of at least $u/2-O(1)$ sites toward the central half. On that string both extensions agree with the word. Their difference is annihilated by the product of their polynomials, of degree $O(d\ln(3d))=o(u)$ and with both ends units. Thus they agree everywhere, contradicting the mismatch. This proves the claimed bound by subsequence selection.
