# Positive Eisenstein approximations to the actual local Graeffe scores

Let $`G_m=\min_P 2^{\deg P}\|P^{[m]}\|_1`$, over minimal polynomials of nontorsion algebraic units. Here $`P^{[m]}`$ raises every root to the $`m`$th power with multiplicity. Put $`c_r=(G_{64r^6}/1024)\bmod 2`$ and $`a_k=\sum_{r\mid k}r c_r`$. A first drop is a strict improvement on the degree-ten Lehmer polynomial at any dyadic width at least 64. For each prime $`p\ne31`$ the bits $`c_{p^j}`$ form an initial segment of ones through exponent $`h`$ inclusive. After a drop $`h`$ is finite. When the benchmark holds $`h=\infty`$. [Derivation of the initial segment](the-local-hecke-spectral-measure-of-the-first-drop-generating-function.md#one-prime-and-one-signed-measure)

Normalize by the benchmark coefficient $`\sigma_j=1+p+\cdots+p^j`$. Let $`V_0=1`$, $`V_1=X`$ and $`V_{j+1}=X V_j-pV_{j-1}`$, and put

~~~math
           \psi_j(X)=V_j(X)/\sigma_j,\qquad
           m_j=a_{p^j}/\sigma_j=\sigma_{\min(j,h)}/\sigma_j .
~~~

On the filled ellipse $`E_p`$ with boundary $`X=pz+z^{-1}`$, $`|z|=1`$, define the best error achievable by a positive probability measure to be

~~~math
       e_{p,h}=\inf_{\nu}\sup_{j\ge0}
               \left|\int_{E_p}\psi_j(X)\,d\nu(X)-m_j\right|.
~~~

At the benchmark $`e_{p,\infty}=0`$ by the atom at $`p+1`$. For all sufficiently large finite $`h`$ there are absolute constants $`0<c<C`$, independent of the prime, such that

~~~math
    \frac{c}{\log(2+h)}\le \frac12-e_{p,h}
                           \le \frac{C}{\log(2+h)} .                    \tag{1}
~~~

The lower bound on this improvement is constructive. A positive measure on the boundary attains the stated accuracy **simultaneously at every prime power** for the given prime. For every prescribed finite prefix, a convex combination of classical weight-two Eisenstein eigenforms of trivial nebentypus, with levels prime to $`p`$, yields exactly those model moments. In particular the strict improvement on one half follows from the actual score structure at every sufficiently late first drop. A uniform improvement by a specified absolute margin would bound all possible finite $`h`$. Estimate (1) quantifies how that margin deteriorates with the location of a hypothetical drop. [Signed approximation and local Eisenstein systems](the-cost-of-approximating-the-local-hecke-moments-on-the-eisenstein-ellipse.md)

## An explicit positive circle measure with a large last Fourier coefficient

Put $`b_i=(i+1)^{-1/2}+(h-i+1)^{-1/2}`$ for $`0\le i\le h`$, and $`D=\sum b_i^2`$. On the unit circle take the probability density $`|\sum_{i=0}^h b_i z^i|^2/D`$ relative to Haar probability. Its Fourier moments $`f_j=f_{-j}`$ are real and nonnegative, vanish for $`j>h`$, and satisfy, with $`L=\sum_{v=1}^{h+1}1/v`$,

~~~math
 f_j\ge\frac1{4L}\quad(0\le j\le h),\qquad
 f_j\le\frac{C_0}{L}\quad(h/2\le j\le h) .                          \tag{2}
~~~

Indeed $`L\le D\le4L`$. The correlation numerator at displacement $`j`$ includes $`\sum_{i=0}^{h-j}[(i+1)(h-j-i+1)]^{-1/2}\ge1`$ by arithmetic–geometric mean. This sum is also bounded above by an absolute constant, by splitting its index interval at the midpoint and summing $`(i+1)^{-1/2}`$ on the first half. When $`j\ge h/2`$ the two correlations using the same end are each bounded by $`2\sqrt{(h-j+1)/(j+1)}`$, and the remaining opposite-end term is bounded by $`(h-j+1)/(j+1)`$. This proves both inequalities. In particular $`f_j\le1`$ for all $`j`$ by Cauchy–Schwarz.

Push this probability to the ellipse by $`z\mapsto pz+z^{-1}`$. Its normalized Hecke moment $`F_j`$ is the weighted average

~~~math
               F_j=\frac{\sum_{v=0}^j p^{-v}f_{|j-2v|}}
                              {\sum_{v=0}^j p^{-v}}.                  \tag{3}
~~~

The identity follows by multiplying the geometric series in the two local parameters $`pz,z^{-1}`$. For $`j\le h`$ every term in the average is at least $`1/(4L)`$. For $`j=h+u`$ with $`u\ge1`$, terms with nonzero $`f`$ have $`v\ge u/2`$. The terms with $`|j-2v|<h/2`$ additionally have $`v>u/2+h/4`$. Thus (2) and the geometric tail give, uniformly in $`p\ge2`$,

~~~math
             0\le F_{h+u}\le C_1(L^{-1}+p^{-h/4})p^{-u/2}.
~~~

The actual target satisfies $`\tfrac12 p^{-u}\le m_{h+u}\le p^{-u}`$. By maximizing $`a t-t^2/2`$ for $`t=p^{-u/2}`$, it follows that $`F_{h+u}-m_{h+u}\le C_2/L^2`$, uniformly at all sufficiently large $`h`$.

Give the atom at $`p+1`$ mass $`A=1/2-1/(32L)`$ and the positive boundary measure in (3) the remaining mass. Before and at $`h`$ this convex mixture has moment at least $`A+(1-A)/(4L)\ge1/2+1/(32L)`$ and at most one. After $`h`$ its excess above the target is at most $`A+C_2/L^2\le1/2-1/(64L)`$ for sufficiently large $`h`$. Its deficit below the target is at most $`1/2-A`$. This proves the constructive half of (1).

The density is a trigonometric polynomial of degree $`h`$. To integrate all its moments through degree $`J`$, sample on all $`N`$th roots of unity with $`N>h+J`$ and $`N\ge3`$. Products with every $`\psi_j`$ for $`j\le J`$ then have all frequencies of absolute value less than $`N`$, so circle and grid integrals agree. The sampled masses are nonnegative and sum to one. Each grid point supplies the prime-power coefficients of a classical normalized Eisenstein system: choose a character with that value at $`p`$ modulo $`p^N-1`$ and pair it with its inverse. The point $`1`$ uses the ordinary weight-two Eisenstein series at an auxiliary prime level different from $`p`$. This is a convex combination of normalized forms, and their coefficients are divided by $`\sigma_j`$ as in the theorem. [Modular realization, including the exceptional trivial character](the-cost-of-approximating-the-local-hecke-moments-on-the-eisenstein-ellipse.md#exact-interpolation-on-the-eisenstein-boundary)

## Why positivity cannot give a larger uniform margin

For $`h\ge2`$ test the moments by the polynomial

~~~math
              Q=\sum_{u=1}^{h-1}\frac{\psi_{h-u}-\psi_{h+u}}{u}.
~~~

On the boundary, put $`q=1/p`$. The geometric series gives
$`\psi_j(pz+z^{-1})=z^j(1-q)/(1-qz^{-2})+O(q^{j+1})`$, uniformly for $`|z|=1`$. The main coefficient has modulus at most one. The remaining sum for the main terms is $`-2iz^h\sum_{u=1}^{h-1}\sin(u\theta)/u`$ when $`z=e^{i\theta}`$, uniformly bounded by summation by parts. The errors from both tails have bounded sum by geometric decay. The maximum modulus principle now gives an absolute bound $`\|Q\|_{E_p}\le C_3`$. On the actual data the test is at least $`H_{h-1}-1`$, where $`H_k=\sum_{u=1}^k1/u`$, because $`m_{h-u}=1`$ and $`m_{h+u}\le p^{-u}`$. Moment errors bounded by $`e`$ change the test by at most $`2eH_{h-1}`$. Every probability measure on the ellipse therefore satisfies $`(1-2e)H_{h-1}\le1+C_3`$. This yields the other half of (1); it applies already using moments through degree $`2h-1`$. [Bound for the sine sum](the-cost-of-approximating-the-local-hecke-moments-on-the-eisenstein-ellipse.md#a-bounded-polynomial-detecting-the-end-of-the-initial-segment)

## Restricting to the real self-adjoint spectrum

At $`p=2`$ restrict the same infimum to positive probabilities on $`[-2\sqrt2,2\sqrt2]\cup\{-3,3\}`$, and write $`e^{\rm real}_h`$ for the resulting error. As $`h\to\infty`$,

~~~math
                   \frac12-e^{\rm real}_h\asymp h\,2^{-h/2}.          \tag{4}
~~~

Indeed $`v_j=(j+1)2^{j/2}/\sigma_j`$ bounds $`|\psi_j|`$ on the tempered interval and is attained at $`2\sqrt2`$. The normalized moments at the two exterior points are $`(\pm1)^j`$. For finite $`h`$, the even target moments tend to zero, so the total mass on these two points is at most the uniform error $`e`$. At the largest even $`j\le h`$, the actual moment equals one and the model moment is at most $`e+v_j`$. This forces $`1-2e\le v_j\ll h2^{-h/2}`$.

For the reverse estimate, put mass $`A=1/2-v_h/8`$ at $`3`$ and the remaining mass at $`2\sqrt2`$. The sequence $`v_j`$ is decreasing: its reciprocal is $`\sinh((j+1)t)/((j+1)\sinh t)`$ at $`t=(\log 2)/2`$, and $`\sinh u/u`$ is increasing on the positive half-line. Through $`h`$ the mixture is at least $`1/2+v_h/4`$. Afterwards $`v_{h+u}\ll v_h(1+u/(h+1))2^{-u/2}`$. For $`u\le2h`$ the excess of this term above $`m_{h+u}\ge2^{-u}/2`$ is $`O(v_h^2)`$ by the quadratic maximum as before. For $`u>2h`$ the term itself is $`o(v_h)`$ uniformly. The discrepancy is therefore at most $`1/2-v_h/16`$ for large $`h`$, proving (4). This construction on the compact real set is an abstract positive spectral measure. The convex approximations on the full ellipse above have the separate realization by genuine modular forms.

## Requiring one fixed level

Fix a level $N$ supporting a weight-two modular eigensystem. There is a prime $p\ne31$ coprime to $N$, an index $J$, and a constant $\delta_N>0$ such that at every finite $h\ge J$ each convex combination of weight-two eigensystems of levels dividing $N$ has uniform error at least $1/2+\delta_N$ at this prime. Here the coefficients of each system are normalized at index one. The comparison includes the cuspidal systems and permits any nebentypus. In particular positive approximations with a strict improvement on one half at every good prime for arbitrarily late cutoffs require unbounded levels.

Take the compositum of the finitely many coefficient fields of the cusp newforms involved and all their conjugates. It contains only finitely many quadratic subfields. Choose $p\equiv1\bmod N$ with $p\ne31$ and $\sqrt p$ outside this field. All Eisenstein systems then have eigenvalue $p+1$ at $p$, since their inducing characters take the value one there. Each cuspidal eigenvalue is $2\sqrt p\cos\theta_l$ with $0<\theta_l<\pi$. Indeed the local parameters have absolute value $\sqrt p$ by the Ramanujan bound and their product is $p$ since the character at $p$ is trivial. Equality at either endpoint would put $\sqrt p$ in the coefficient field. The oldforms have the same local systems at this good prime. [Newform coefficient fields and Hecke recurrence](https://www.wstein.org/books/modform/modform/newforms.html) · [Ramanujan bound for eigenforms, §2.3](https://irma.math.unistra.fr/~guoniu/papers/p123vanish.pdf#page=4)

For the finitely many angles choose $k\ge4$ with every $k\theta_l$ sufficiently close to zero modulo $2\pi$. Arbitrarily large such simultaneous returns exist by compactness of the torus, by taking differences of widely separated powers in arbitrarily small boxes. At $J=k-2$ the numerator $\sin((k-1)\theta_l)$ is then strictly negative for every $l$. The formula for $V_J$ gives $\psi_J\le-\kappa$ for all these cusp systems and some $\kappa>0$. All their $\psi_j$ tend to zero as $j\to\infty$. For a convex combination of Eisenstein mass $A$, the tail therefore forces error at least $A$, while for finite $h\ge J$ the reading at $J$ forces error at least $(1+\kappa)(1-A)$. The larger bound is at least $(1+\kappa)/(2+\kappa)>1/2$. If there are only Eisenstein systems the tail gives error one directly.

At level 31 the two good primes 2 and 3 allow a separate test even when the modular approximant is an arbitrary linear combination. The three normalized readings there have distance at least $3/20$ from the modular coefficient plane after **every** drop. [The positive Hecke projector at level 31](a-positive-hecke-projector-for-the-first-drop-generating-function.md#the-projector-and-its-sign-on-the-actual-coefficients)
