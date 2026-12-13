# How many short power substitutions one binary endpoint can predict

Let $p>n$, and let $y$ have multiplicative order at least $n$ in $\mathbb F_p$. For a binary word $b$ of length $n$ let
$$
 U_j(b)=\sum_{i=0}^{n-1} b_i y^{ij}\pmod p,\qquad V_t(n)=\sum_{s=0}^{\min(t,n)}\binom ns .
$$
Let $E_2=-\ln\Pr(U_1(B)=U_1(B'))$ for independent uniform words. Fix $1\le r<n$, put $t=2r+1$, and let $J=(U_j,U_{-j})_{1\le j\le r}$. With $K_t=(2t+1)(2t(n-1)+1)$,
$$
 \max_u\Pr(J(B)=u)\le \min(1,K_t/V_t(n)),\qquad
 \Pr(J(B)=J(B')\mid U_1(B)=U_1(B'))\le e^{E_2}K_t/V_t(n).                 \tag{1}
$$
In particular if the original endpoint determines all these readings, every ordinary binary fiber has at most $2^n K_t/V_t(n)$ words, and $|S_n(y)|\ge V_t(n)/K_t$. The same lower bound up to the factor $\Pr(J(B)=J(B')\mid U_1(B)=U_1(B'))$ applies to $e^{E_2}$ if the equality implication holds only for a fraction of original collisions. All assertions use the same bits in the same field.

## Decoding sparse changes

Append the integer weight $w(b)=\sum b_i$ and the integer sum of occupied indices $s(b)=\sum ib_i$ to $J$. Two distinct words with these augmented readings have Hamming distance at least $4r+4$. To prove this, cancel their common sites. The remaining sets $A,B$ have the same size $h$. If their distance is at most $4r+2$ then $h\le2r+1$. Write $X_A=\{y^i:i\in A\}$, and similarly for $B$. These are sets since $\operatorname{ord}(y)\ge n$. Their products agree because $s(b)$ agrees. Denote this product by $P$.

Newton's identities from the first $r$ forward readings recover the elementary symmetric functions $e_1,\ldots,e_{\min(r,h)}$ of each set. Divisions by integers up to $h$ are valid since $h\le n<p$. Applying the same identities to the inverse readings recovers the highest coefficients from $e_{h-j}(X)=P e_j(X^{-1})$. The lists meet or adjoin for $h\le2r+1$, including the known leading and constant coefficients. Thus the two monic root polynomials are identical, hence so are $A$ and $B$. The same proof works with $y$ replaced throughout the tested powers by any $z$ of order at least $n$.

Inside any Hamming ball of radius $t$, the weight and the sum of occupied indices have at most $2t+1$ and $2t(n-1)+1$ possibilities respectively. Within any fixed values of $J,w,s$ the ball contains at most one word, since two such words would be at distance at most $2t$. Double-count pairs consisting of a word in a given $J$-fiber and a center at distance at most $t$. This yields the first bound of (1), including $t\ge n$ by interpreting $V_t$ as $2^n$. The collision probability of $J$ is at most its largest atom, and equality of $J$ includes equality of $U_1$. Division by $e^{-E_2}$ proves the second bound.

On the sparse layer of all $t$-subsets, when $t\le n$, the product checksum has at most $t(n-t)+1$ possibilities, because the minimum and maximum sums of $t$ indices differ by $t(n-t)$. Thus $J$ already attains at least $\binom nt/[t(n-t)+1]$ values on that layer. At $p=13$, $y=2$ of order 12 and width six, the distinct triples $\{1,2,5\}$ and $\{0,3,4\}$ have the same forward and inverse readings $(12,2)$. Their index sums are eight and seven. This shows why the checksum enters the exact triple decoder.

For forward readings alone $J^+=(U_j)_{1\le j\le r}$, equality of weight suffices when $h\le r$. The ball argument gives $\Pr(J^+=u)\le(2r+1)/V_r(n)$. With the product checksum one can use radius $r+1$, at a cost $K_{r+1}$ in the numerator. The forward-only bound applies when nothing about reversal is available.

## What fails at an ordinary endpoint with a large fiber

Fix any $U_1$-fiber $F$ of size $L>0$, and sample uniformly in it. Write $E_F=\ln(2^n/L)$. Every conditional $J$ probability is bounded by $e^{E_F}K_t/V_t(n)$. Hence the sum of the conditional Shannon entropies of the $2r-1$ additional readings at this *same endpoint* is at least
$$
 [\ln V_t(n)-\ln K_t-E_F]_+ .                                            \tag{2}
$$
This follows from the min-entropy bound and subadditivity of Shannon entropy. Thus some single reading already has at least $\exp([\ln V_t-\ln K_t-E_F]_+/(2r-1))$ distinct values in $F$. For $J^+$ the analogous assertion has numerator $[\ln V_r(n)-\ln(2r+1)-E_F]_+$ and denominator $r-1$ for $r\ge2$.

For example let $n=\lfloor\log_2 p\rfloor$ at a sequence of high-order multipliers with $E_2=o(n)$ and $E_2/\ln n\to\infty$. The latter condition follows from the [original-width lower bound](how-the-shortest-relation-controls-binary-collisions-and-closed-walk-meetings.md). Write $D=\ln(n/E_2)$. For fixed $\epsilon>0$, take
$$
 r=\Big\lceil\frac{(1+\epsilon)E_2}{2D}\Big\rceil .
$$
Then $\ln V_{2r+1}(n)\ge(1+\epsilon-o(1))E_2$, by $\binom nt\ge(n/t)^t$, while $\ln K_t=o(E_2)$. Almost every original collision differs on at least one tested positive or negative power: the fraction evading *all* tests is at most $\exp[-(\epsilon-o(1))E_2]$. In each largest original fiber one has $E_F\le E_2$. Consequently some one of the tested substitutions takes at least $(n/E_2)^{\epsilon/(1+\epsilon)-o(1)}$ values there. If positive strides are required, take $r=\lceil(1+\epsilon)E_2/D\rceil$ and use the forward-only estimate, which gives the same two conclusions.

For any $z$ with order at least $n$, the analogous moment test at $z^{\pm j}$ still works **conditioning on the original endpoint at $y$**, including when $y$ is unrelated to $z$. The first proof applies to $z$. The probability of agreement at $y$ and all the probes is bounded by the unconditional collision probability of the vector at $z$, yielding the same bound after division. The entropy conclusion in (2) then uses at most $2r$ additional readings, or $r$ in the forward-only version.

There is also a test involving a different characteristic. Let $\mathcal R_{n,y}$ contain all signed differences of equal original words and choose a finite field $K$ of characteristic $\ell>2r+1$ with a unit $z$ of order at least $n$. If every $W\in\mathcal R_{n,y}$ vanishes at $z^{\pm j}$ for $1\le j\le r$, then $e^{E_2}\ge V_{2r+1}(n)/K_t$. Indeed the field calculation on residual sets of size at most $2r+1$ uses only divisions by integers up to $r$, distinct nodes, and the integer product checksum. The hypothesis transfers joint equality from $\mathbb F_p$ to $K$. It can be checked by reducing the signed return polynomials modulo $\ell$ and evaluating their common divisor at the prescribed roots. Equivalently, whenever $z^{\pm j}$ is a rational reading $a/b$ modulo $\ell$, with $\ell\nmid b$, it suffices that $\ell$ divide the width-$n$ homogeneous evaluations at $(a,b)$ of every signed return. One can even take $\ell>r$, since only Newton divisions up to $r$ are used.

The argument takes place entirely in the finite prime group and gives a quantitative obstruction to predicting all small power substitutions from one ordinary endpoint. A linear lower bound for the entropy of the single prescribed endpoint would still require controlling how much information is gained by those substitutions.

## Exact finite checks

The checks enumerate every word, grouping by each probe vector and by the weight and index checksums. A total of 731 parameter choices were checked. The sparse decoder was tested for both signs and for the forward-only variant at every nonzero multiplier of order at least the width, for primes 7, 11, 13, 17, 19 and widths up to eight, with $1\le r\le\min(3,n-1)$. Each equal pair of augmented signed observations had Hamming distance at least $4r+4$. The finite support and conditional collision bounds in (1) held throughout.
