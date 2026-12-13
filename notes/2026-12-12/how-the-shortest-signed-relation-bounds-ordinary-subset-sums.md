# How the shortest signed relation bounds ordinary subset sums

Let $a_1,\ldots,a_n$ be an indexed list in the prime cycle $\mathbb F_p$. Write $S$ for its ordinary subset sums and $\rho$ for the largest probability of one such sum under independent fair bits. Suppose that no nonempty sum with coefficients $\pm1$ on at most $2h$ distinct sites vanishes. At fixed $h\ge1$ and $n=\lfloor\log_2p\rfloor$, the following orders hold for every such list, including a list of powers of any multiplier.

```math
          |S|\gg_h n^{h+1},\qquad \rho\ll_h n^{-h-1/2}.                 \tag{1}
```

Both exponents are sharp for lists in prime cycles. More generally, for every $h=o(n)$ there exist lists of this length, still avoiding every signed relation on at most $2h$ sites, for which $|S|=\exp(o(n))$. These examples use arbitrary sites. A proof of uniform exponential growth on the geometric list $1,x,\ldots,x^{n-1}$ with $`\mathop{\mathrm{ord}}_p(x)>p^{1/3}`$ would therefore have to use the geometric progression or an additional property it forces.

The elementary Hamming bound gives $\rho^{-1}\ge\sum_{j\le h}\binom nj$, since every endpoint fiber is a binary code of minimum distance greater than $2h$. The support estimate below gains a full power of $n$ at fixed $h$. The Fourier estimate gains half a power for every individual fiber. [Hamming bound in the ordinary word](what-repeated-random-cuts-recover-from-one-ordinary-collision.md)

## Growth by adding one available site

Put $m=\lfloor n/3\rfloor$, take $1\le h<m$, and let $b=\binom mh$. On any $m$ sites, all the $h$-element subset sums are distinct. Otherwise cancelling the shared sites gives a forbidden signed relation. The following bound holds for all primes.

```math
          |S|\ge\min\left\{p/2,\ b+\frac{m(b-1)}{6h}\right\}.           \tag{2}
```

Start with all ordinary sums $A$ on the first $m$ sites, so $|A|\ge b$. For $t\in\mathbb F_p$ set $d_A(t)=|(A+t)\setminus A|$. This is half the size of the symmetric difference, so $d_A(t+u)\le d_A(t)+d_A(u)$. When $|A|<p/2$, choose any $m$ unused sites and let $B$ be their $h$-element sums. For $j=\lceil(2|A|-1)/(b-1)\rceil$, Cauchy–Davenport gives $|jB|\ge2|A|$. Here $jB$ allows repetitions. Since $\sum_t|A\cap(A+t)|=|A|^2$, some $t\in jB$ has $d_A(t)\ge|A|/2$. This $t$ is a sum of $jh$ available site values, allowing repetitions. At least one of those sites $a$ satisfies $d_A(a)\ge|A|/(2jh)$. The choice $|A|\ge b$ gives $j\le3|A|/(b-1)$, hence adding this site's fair binary choice increases the support by at least $(b-1)/(6h)$. Consume the site once. There are at least $m$ such steps unless the support already exceeds $p/2$. This proves (2). The same argument works using any lower bound for $|B|$ on the remaining sets of sites.

There are absolute $c,C>0$ such that
```math
 n\ge C h^3\ln(en/h)\quad\Longrightarrow\quad
 |S|\ge\min\left\{p/2,\ \frac{cn}{h^2}\binom nh\right\}.             \tag{3}
```
Start this time from $`A=\{0\}`$ and take $M=\lfloor n/(4h)\rfloor$ steps. At every step use $n-M$ unused sites to form $B$. Its size $b=\binom{n-M}h$ is at least $\binom nh/2$ by the union bound for a uniform $h$-subset meeting the other $M$ sites. While $|A|\le b/2$, one may take $j=1$, and each step multiplies the support by at least $1+1/(2h)$. Within $O(h\ln(2b))$ steps the support reaches $p/2$ or $b/2$. This takes at most $M/2$ steps under the hypothesis of (3), since $\ln b\le h\ln(en/h)$. Thereafter $j\le4|A|/(b-1)$ suffices and each step adds at least $(b-1)/(8h)$ to the support, giving (3).

## Bounding every individual endpoint

Put $N=\binom nh$ and let $\nu$ be uniform on the $N$ sums of exactly $h$ sites. For a frequency $\xi$ let $t_i\in[-1/2,1/2]$ be the centered representative of $\xi a_i/p$ modulo one and set $W(\xi)=\sum_i t_i^2$. Sampling a uniform $h$-subset $I$ without replacement gives
```math
 \mathop{\mathrm{Var}}\left(\sum_{i\in I}t_i\right)
 =\frac{h(n-h)}{n(n-1)}\sum_i(t_i-\overline t)^2
 \le\frac hn W(\xi).
```
After removing the phase of the mean, $\cos v\ge1-v^2/2$ shows that $|\widehat\nu(\xi)|\ge1-2\pi^2 h W(\xi)/n$. Write $u=n/(4\pi^2 h)$ and $`D_y=\{\xi:W(\xi)\le y\}`$. By Parseval, $|D_u|\le4p/N$. Suppose $N>4$, so this is a proper subset. For $0<y\le u$, set $j=\lfloor\sqrt{u/y}\rfloor$. The triangle inequality for the vector of circle distances gives $jD_y\subset D_u$. Cauchy–Davenport then gives
```math
                 |D_y|\le1+\frac{8p}{N}\sqrt{y/u}.                      \tag{4}
```
The absolute Fourier transform of the fair-bit sum is $\prod_i|\cos(\pi t_i)|\le e^{-2W(\xi)}$. Fourier inversion bounds $\rho$ by the average of this product. Integrating (4) against $`2e^{-2y}\,dy`$ up to $u$, and bounding the remaining part by $e^{-2u}$, yields
```math
                 \rho\le p^{-1}+\frac C N\sqrt{h/n}+e^{-2u}.            \tag{5}
```
This level-set argument uses the Fourier transform of the uniform distribution on the original, distinct $h$-site sums. The finite-field method of Halász and its distinct-coefficient application are described by Tao and Vu. [Tao and Vu, Lemma 7.15](https://math.bme.hu/~gabor/oktatas/SztoM/TaoVu.AddComb.pdf#page=306) · [Finite-field proof at one site per sample](../../solved-conjectures/research/lehmer-mahler-measure/three-fixed-block-constructions-for-every-prime-cycle.md)

The half-power improvement is uniform up to $h\le c\sqrt n$ for an absolute $c>0$. For all sufficiently large $n$ in this range,
```math
                       \rho\le p^{-1}+\frac C N\sqrt{h/n}.              \tag{6}
```
To retain the Hamming gain on frequencies with $W(\xi)>u$, use
```math
 \sqrt{1-v}\le e^{-v/4}(1-v/4)\qquad(0\le v\le1).
```
Taking logs and differentiating proves the inequality for $v<1$. Set $v_i=\sin^2(\pi t_i)\ge4t_i^2$. Choose a random set $J$ by retaining each original site independently with probability $1/4$. If $\mu_J$ denotes the fair binary distribution on these sites, multiplying the scalar inequalities gives
```math
       \prod_i |\cos(\pi t_i)|
           \le e^{-W(\xi)}\,\mathbb E_J |\widehat\mu_J(\xi)|^2.
```
Parseval turns the average of the squared transform into the collision probability on $J$, at most its largest atom. When $|J|\ge n/8$ and $h\le n/32$, the Hamming bound on those same sites gives a largest atom at most $16^h/N$. Indeed $\binom{|J|}{h}/\binom nh\ge16^{-h}$. The complementary event has probability at most $e^{-n/32}$ by the binomial tail inequality. Thus the frequencies above $u$ contribute at most $e^{-u}(16^h/N+e^{-n/32})$. On $W\le u$, integrating (4) includes the endpoint term $e^{-2u}|D_u|/p$, which is absorbed into $C/(N\sqrt u)$ for $u\ge1$. For sufficiently small absolute $c$, $h\le c\sqrt n$ gives $h\ln16\le u/2$, while $\ln N=o(n)$ uniformly in that range. These estimates imply (6).

## Sharpness in a prime cycle and the role of the geometric list

Fix $h\ge2$. Choose a power of two $q$ with $n\le q<2n$. The Bose–Chowla theorem supplies $q$ residues modulo $q^h-1$ for which an unordered $h$-term sum, allowing repetitions, determines its multiset. Choose $n$ of their representatives in $[0,q^h)$ and add $(2h+1)q^h$ to every representative. Any vanishing signed sum on at most $2h$ distinct sites must have equally many positive and negative signs because the translation dominates the unshifted sum. Each side then has at most $h$ summands. Pad both sides with the same elements and apply Bose–Chowla. Their multisets coincide, which is impossible for a nonempty reduced signed sum. For $h=1$ use the integers $3n+1,\ldots,4n$. [Bose–Chowla theorem and proof, via Nathanson's Theorem 1](https://arxiv.org/abs/2104.12711)

All sites are positive integers of size $O_h(n^h)$. At $n=\lfloor\log_2p\rfloor$ the whole sum fits below $p$ for all large primes, so the same sparse exclusion holds modulo $p$ and $|S|=O_h(n^{h+1})$. The fair sum has variance $O_h(n^{2h+1})$, by independence. Chebyshev puts at least half its mass in an interval of $O_h(n^{h+1/2})$ integers, so $\rho\gg_h n^{-h-1/2}$. This proves both sharpness assertions.

For growing $h=o(n)$ there is an elementary alternative that controls the size without the constant from the fixed-$`h`$ construction. Take
```math
             L=2\sum_{k=1}^{2h}2^k\binom nk.
```
Choose the $n$ sites independently and uniformly in $`\{1,\ldots,L\}`$. For each nonempty signed pattern counted in the sum, fixing all but one participating site leaves at most one integer choice that vanishes. A union bound gives probability at most $1/2$ of any forbidden relation. Moreover $\ln L=O(h\ln(en/h))=o(n)$, so $nL<p$ for all large $n=\lfloor\log_2 p\rfloor$. One may use the same chosen list modulo every prime of that width. All ordinary sums lie in an interval of length $nL+1$, with
```math
        \ln |S|\le 2h\ln(en/h)+O(h+\ln n).
```
In particular even excluding signed relations at every sublinear cutoff specified in advance permits subexponential support for arbitrary lists. For fixed $h$, (1) measures exactly how much support and min-entropy those exclusions alone force.
