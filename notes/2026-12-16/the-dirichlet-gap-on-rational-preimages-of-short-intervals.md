# The Dirichlet gap on rational preimages of short intervals

Let $p$ be prime, $n=\lceil\log_2 p\rceil$, and $x\in\mathbb F_p^\times$ have order at least $n$. On the additive group take the random walk whose step is uniformly chosen from the labeled list $\pm x^i$, $0\le i<n$. Let $R\in\mathbb F_p(T)$ be a reduced rational function of degree $D\ge1$ with a finite pole over $\overline{\mathbb F}_p$. Let $I$ be an arithmetic progression of nonzero step and length $M\le p^{1-\epsilon}$ with $0<\epsilon<1$. Set $E=R^{-1}(I)\cap\mathbb F_p$, excluding poles, and $a=\lceil 2D/\epsilon\rceil$. All constants below are absolute.

* For any probability law $\nu$ on the field, write $V_x(\nu)=n^{-1}\sum_{i<n}\|\nu-T_{x^i}\nu\|_1$, where $T_v$ is additive translation by $v$. Then

~~~math
 \nu(E)\ \ll\ a^6\left(\sqrt{\frac{\log(2n)}{n}}+V_x(\nu)\right).       \tag{1}
~~~

* If $a^6\sqrt{\log(2n)/n}$ is below a sufficiently small absolute constant, the least Dirichlet eigenvalue of the normalized walk Laplacian on every nonempty such $E$ satisfies $\lambda_D(E)\gg a^{-12}$. In particular every nonempty $U\subseteq E$ has average one-step escape probability $\gg a^{-6}$ under the uniform law on $U$.
* Write $S$ for the ordinary subset sums of the $n$ powers and $Z$ for a sum with independent fair bits. If $\Pr(R(Z)\in I)\ge\eta$, then

~~~math
                  \log |S|\ \gg\ n\eta^2(\epsilon/D)^{12}.             \tag{2}
~~~

These bounds hold with the coefficients, progression, degree, and exponent deficit chosen at the observed prime. For instance, if $g=(\log |S|)/n\to0$ and an interval captures fixed positive mass under a map of bounded degree with a pole, its length is at least $p^{1-O(g^{1/12})}$. For degrees and lengths held fixed in the exponent, the polynomial case has a separate bound using the leading coefficient. [Polynomial images of the word](polynomial-images-of-ordinary-subset-sums-in-short-progressions.md) · [Earlier result for projective transformations](projective-intervals-of-every-fixed-sublinear-power-at-the-original-binary-width.md)

## Integer equations from several hits on one segment

Normalize the output by an affine change so that $I=[0,M)$ modulo $p$. This preserves every finite pole. Put $L=\lfloor\sqrt{n/\log(2n)}\rfloor$ and $s=\lceil K a^6\rceil$, where $K$ is a sufficiently large absolute constant fixed below. It suffices to prove (1) when $a^6\sqrt{\log(2n)/n}\le c_0$ for a sufficiently small absolute $c_0$. Otherwise increase the implied constant and use $\nu(E)\le1$. This also allows us to take $n$ sufficiently large.

In each direction $x^i$ partition the field into consecutive blocks of lengths between $L$ and $2L$, merging the last short remainder. A block with at least $s$ members of $E$ is called rich. Fix $z\in E$ in a rich block and any finite pole $\beta$ in the algebraic closure of the residue field. We claim that $(\beta-z)x^{-i}$ lifts to an algebraic number of degree at most $a$ and absolute logarithmic Weil height at most

~~~math
                  H_0=\frac{2a^2\log M}{s}
                             + C a^2 L\log(4aL) .                      \tag{3}
~~~

Choose $s$ distinct integers $|j|\le2L$ giving hits, with their output representatives $0\le k<M$. Modulo $p$ the relation is $k=N_i(j)/D_i(j)=R(z+jx^i)$, with coprime polynomials of degrees at most $D$ and nonzero denominators at the hits. Use the integer evaluation matrix with columns $1,j,\ldots,j^a,k,jk,\ldots,j^ak$. Modulo $p$, multiplying its rows by $D_i(j)$ shows its rank is at most $a+D+1$. Every square minor of size $2a+2$ is therefore divisible by $p^{a+1-D}$ by Smith normal form. Its magnitude is at most

~~~math
           (2a+2)!\,(2L)^{a(a+1)} M^{a+1}<p^{a+1-D}.
~~~

Indeed $\epsilon(a+1)-D\ge1$ and $a^2\log(4aL)=o(n)$ uniformly in the nontrivial range. The matrix has a rational relation $U(j)=kQ(j)$ of degrees at most $a$. Neither polynomial is zero, since there are more than $a+D$ inputs and a zero output has at most $D$ preimages. Cancel their polynomial gcd and discard at most $a$ inputs, leaving $s'\ge s-a$. Scale both to make $Q$ primitive integral. On all retained inputs $Q(j)\ne0$.

Put $B=\max |[T^u]Q|$. Interpolating $U$ at $a+1$ inputs gives a positive integer $l$ with $lU$ integral, $p\nmid l$, and

~~~math
       \log\|lU\|_{\rm coeff}\le \log M+\log B+O(a^2\log(4aL)).
~~~

Here $l$ can be their absolute Vandermonde determinant, whose prime factors are at most $4L$. The bound follows from $|U(j)|\le M(a+1)(2L)^aB$ and the Lagrange numerator coefficient bound $(1+2L)^a$. With equality on $s'>a+D$ inputs, reduction gives $(lU)D_i=(lQ)N_i$ as a polynomial identity. Consequently $D_i$ divides the nonzero reduction of $Q$, so $(\beta-z)x^{-i}$ is a root of that reduction.

For the height bound we may suppose $Q$ has positive degree, as the divisibility just proved excludes constant $Q$. Every retained $Q(j)$ divides the nonzero integer $J=\operatorname{Res}(Q,lU)$ by the integral resultant identity. Its log magnitude is at most $a\log M+2a\log B+O(a^3\log(4aL))$ by Hadamard. Let $V=((4L)!)^{a(a+1)/2}$. At most $a$ of the retained values have valuation higher than $v_\ell(V)$ at any prime $\ell$. Otherwise inverting the Vandermonde matrix of $a+1$ such inputs would contradict the primitiveness of $Q$ since its determinant divides $V$. Thus $\prod_j |Q(j)|\le V^{s'}|J|^a$. Conversely, at all but at most $a$ inputs,

~~~math
              |Q(j)|\ \ge\ B/\big((a+1)(1+2L)^a\big)
~~~

by Lagrange interpolation on any $a+1$ inputs. The other factors are positive integers in absolute value. Taking logs in the two product bounds gives

~~~math
 (s'-a-2a^2)\log B
 \le a^2\log M+O\big(s'a^2 L\log(4aL)+a^4\log(4aL)\big).
~~~

Since $s'-a-2a^2\ge s/2$, $\log((a+1)B)$ satisfies (3) with an absolute $C$. Each root of the reduction of a primitive polynomial lifts to an integral root in $\overline{\mathbb Q}_p$: factor there using $T-\gamma$ for integral roots and $1-T/\gamma$ for roots with negative valuation. The remaining scalar is a unit by the multiplicativity of the Gauss norm. A nonzero residual root thus gives a unit at the chosen place with that residue. Its degree is at most $a$ and its height at most $\log((a+1)B)$ by the coefficient bound for Mahler measure and multiplicativity. This proves (3). [Projective interpolation and resultant argument](projective-intervals-of-every-fixed-sublinear-power-at-the-original-binary-width.md#a-bounded-degree-equation-with-a-small-denominator-polynomial)

## How often a fixed point can belong to a rich block

Here is the degree dependence of the orbit count needed in (3). For $u\ne0$ in $\overline{\mathbb F}_p$, fewer than $n/2$ of the sites $u x^{-i}$ can have lifts of degree at most $a$ and height at most $H$ if $a^4(1+H)\le c n$ for a sufficiently small absolute $c$. To see this, suppose at least $n/2$ sites are selected. Their smallest gap $h$ is at most three, and the ratio $w$ of two lifts at that gap has degree at most $a^2$, height at most $2H$, and residue $x^{-h}$. All the lifts are viewed at their chosen residues in a common $p$-adic algebraic closure. If $w$ is torsion, its order is at most $2a^4$ by $\varphi(m)\ge\sqrt{m/2}$, incompatible with $\operatorname{ord}(x^{-h})\ge n/3$. Otherwise $h_{\rm abs}(w)\gg a^{-4}$ by Voutier's bound and the bounded-degree cases. [Voutier's height bound](https://arxiv.org/abs/1211.3110)

For selected positions $i<j$ with lifts $y_i,y_j$, the algebraic number $(y_j/y_i)^h w^{-(j-i)}$ reduces to one, even when $u$ belongs to an extension of the prime field. Its degree is at most $a^4$. Unless it equals one, the product formula applied after subtracting one gives

~~~math
        \log p\le a^4\big(\log 2+2hH+(j-i)h_{\rm abs}(w)\big).
~~~

Separate consecutive selected positions into blocks at gaps at least $\log p/(2a^4 h_{\rm abs}(w))$. Inside each block the identity holds and telescopes, bounding its span by $2hH/h_{\rm abs}(w)$. By minimum spacing each block contains at most $1+2H/h_{\rm abs}(w)$ sites. There are at most $1+2na^4 h_{\rm abs}(w)/\log p$ blocks. Using $h_{\rm abs}(w)\le2H$ and $n\asymp\log p$, their product is $O(1+a^4H)$, less than $n/2$ on choosing $c$ small. [Short orbit count over the prime field](how-many-small-height-readings-fit-in-a-short-orbit-of-powers.md#spacing-inside-a-block)

Now $a^4 H_0\le 2\log p/K+C a^6 L\log(4aL)$. Choose $K$ sufficiently large, then $c_0$ sufficiently small, so that $a^4(1+H_0)\le c n$. With $u=\beta-z\ne0$, the orbit count proves that **every** $z\in E$ lies in a rich block in fewer than half the directions. This bound holds before any distribution on endpoints is chosen.

## Escape from the interval preimage

On a block the largest value of $\nu$ is at most its block mean plus its total variation along consecutive steps inside the block, using the sum of the absolute differences. The mass of $E$ in blocks that are not rich is consequently at most $s/L+s\|\nu-T_{x^i}\nu\|_1$ for each $i$. Averaging over directions counts at least half the mass of $E$. This proves (1).

Take $\nu$ uniform on $U\subseteq E$. Its average escape probability is $V_x(\nu)/2$, since for each step the two sides of the translated symmetric difference have equal size. The preceding proof gives $1/2\le s/L+s V_x(\nu)$. The size hypothesis ensures $s/L\le1/4$, after decreasing its absolute constant. Hence the conductance of every subset of $E$ is at least $1/(8s)$. For completeness let $K_x$ denote the symmetric walk matrix and set $h_E$ to the least such conductance. For $f$ supported on $E$, integrate the boundaries of the level sets of $|f|^2$ to get

~~~math
 2h_E\|f\|_2^2\ \le\sum_{v,w}K_x(v,w)\big||f(v)|^2-|f(w)|^2\big|
 \ \le\ \sqrt{8\langle f,(I-K_x)f\rangle\|f\|_2^2}.
~~~

The last inequality is Cauchy–Schwarz and the symmetry of $K_x$. It gives the stated Dirichlet gap. [Chung on local cuts and Dirichlet eigenvalues](https://www.sciencedirect.com/science/article/pii/S002437950600351X)

Finally the fair binary law satisfies $V_x(\operatorname{law}Z)\le4\sqrt{2g}$ by the entropy bound for translation by each original power. Since every new nonzero direction adds a residue until saturation, $|S|\ge n+1$ for all sufficiently large $p$. This absorbs the first term in (1) and gives (2), extending to the bounded primes by changing the constant. Establishing exponential growth for every eligible multiplier still requires an argument for laws that avoid all these rational preimages. [Translation estimate for the original bits](one-arithmetic-progression-in-any-projective-image-of-the-fair-binary-word.md#every-original-power-is-an-approximate-translation-of-the-fair-law)
