# Valuation profiles from high moments of sums

## Products at different shifts

Take an $n$-bit prime $p$, with $n=2^j$, and $x$ of order at least $n$ modulo $p$. Write

~~~math
       A=\sum_{i=0}^{n-1}\{0,x^i\},\quad S=\ln|A|,\quad
       s=S/n,\quad L=\ln(1/s).
~~~

Use [retained near-minimizers](independent-binary-readings-at-many-powers-of-one-multiplier.md#a-cartesian-product-inside-the-joint-image). Thus for the minimum $`s_j`$ of $s$ at length $2^j$ suppose $`i^3s_i\ge j^3s_j`$ for $`j<i\le2j`$, $`s_j\to0`$ and $`s\le(1+O(1/j))s_j`$. For $0\le h\le n$ put

~~~math
   D_h=\big((A-A)\cap x^{-h}(A-A)\big)\setminus\{0\},
                     \qquad b_h=\ln|D_h|.
~~~

The sets are nonempty for all sufficiently large lengths, as shown below. Use a list $`h_1,\ldots,h_q`$ of shifts, allowing repetitions. Let $r(z)$ count ordered factorizations $`z=z_1\cdots z_q`$ in the prime group with $`z_i\in D_{h_i}`$.

**Theorem.** Uniformly for $2\le q\le c/s$ with $c>0$ a sufficiently small absolute constant,

~~~math
       \boxed{\displaystyle
          \ln\max_z r(z)\ll s^{1/3}\sum_{i=1}^q b_{h_i}.}           \tag{1}
~~~

This is a bound at the scale of the actual overlaps, including when every $`h_i=n`$. In particular the log size of the product set is at least $`(1-O(s^{1/3}))\sum_i b_{h_i}`$. All factors here range over their entire nonzero sets. The proof sharpens the [earlier profile count (8)](../2026-12-23/products-in-the-overlap-of-two-binary-blocks.md#all-nonzero-factors-without-choosing-a-subset) by using moments in the additive group. A bound on norms from the shift excess handles degrees much smaller than the ambient length.

## An exact count for two lists of intersections

For a list $`a=(a_1,\ldots,a_k)`$ of nonzero residues, write

~~~math
    F_h^+(a)=\#\{u\in D_h:a_i u\in D_h\text{ for all }i\},\qquad
    F_g^-(a)=\#\{v\in D_g:a_i^{-1}v\in D_g\text{ for all }i\}.
~~~

Use $`r_{h,g}(z)`$ for the two-factor count in (1). At **every prime**, for any $k\ge1$,

~~~math
             \sum_a F_h^+(a) F_g^-(a)=\sum_{z\ne0}r_{h,g}(z)^{k+1}.
                                                                         \tag{2}
~~~

Indeed the two witnesses $u,v$ and the list are equivalent to the $k+1$ ordered representations $`(u,v),(a_i u,a_i^{-1}v)`$ of the same product. Conversely a list of representations determines $u,v$ from the first and then each $`a_i`$ by division.

Let $`N_k(T;h,g)`$ count the lists with $`F_h^+(a)F_g^-(a)\ge\exp(b_h+b_g-T)`$ for $`0\le T\le b_h+b_g`$. Under the hypotheses of (1), simultaneously for **all** $k\ge1$,

~~~math
       \boxed{\displaystyle
        \ln\max(1,N_k(T;h,g))\le T+C k s^{1/3}(b_h+b_g).}            \tag{3}
~~~

In fact bound the right side of (2) by $`|D_h||D_g|\max_z r_{h,g}(z)^k`$ and apply (1) with just two factors. For $T$ comparable to $`b_h+b_g`$ the leading upper bound $(1+o(1))T$ therefore holds through $k=o(s^{-1/3})$. The estimate also allows $T$ arbitrarily small. Compare the [direct projective height count](simultaneous-forward-and-inverse-intersections.md#counting-lists-of-slopes-in-the-original-prime-group), which can be stronger when $T$ is small compared with $S$ and $h=g=0$.

For a finite growth test take a nonempty set $E$ of slopes and let $\delta>0$ be the probability of this event on $k$ independent uniform draws from $E$. Writing $`u_+=\max(u,0)`$ gives

~~~math
                s\gg
           \left(\frac{(\ln|E|-(T+\ln(1/\delta))/k)_+}
                            {b_h+b_g}\right)^3 .                    \tag{4}
~~~

A positive absolute lower bound for this ratio before cubing, with the parameters allowed to vary at one exact minimizer per sufficiently late retained length, would give uniform exponential growth by the [retained index argument](../2026-12-23/doubling-near-the-smallest-ordinary-binary-count.md#lifting-a-choice-near-the-minimum). We do not have that lower bound.

## A profile bound for an arbitrary finite set

Take a nonempty finite set $C$ of nonzero elements of a number field and $m\ge1$ absolute values. At archimedean places use the usual absolute value and record $`\lfloor\log_2|z|\rfloor`$. At a finite place record the integer valuation. Let $P$ be the number of distinct resulting vectors on $C$. For any integer $l\ge2$, writing $lC$ for the sum of $l$ copies, we claim

~~~math
                  \boxed{\displaystyle
                    \ln P\le\frac{\ln|lC|}{l}+O(m\ln(2l)).}        \tag{5}
~~~

Choose one representative for each vector and call the resulting set $V$. On the dual torus of the finitely generated free abelian group spanned by $C$, with Haar probability, write $`f=\sum_{z\in V}\chi_z`$ for the sum of the corresponding characters. Split $f$ into sums $`f_b`$ according to the bins at the first place.

In each relation contributing to $`\int|f|^{2l}`$, the two largest absolute values occur at distinct positions and are within a factor $2l-1$ by the triangle inequality. At a finite place they must agree by the ultrametric inequality. Their bin indices therefore differ by at most $`a=1+\lceil\log_2(2l)\rceil`$. Sum over choices of the two positions and these bin indices, dropping the other restrictions on which positions are largest. This is an upper bound since each expanded integral counts relations with nonnegative weights. Hölder's inequality on the resulting products of $2l$ factors gives

~~~math
 \begin{aligned}
       \|f\|_{2l}^{2l}
          &\le (2l)^2\|f\|_{2l}^{2l-2}
                   \sum_{|b-c|\le a}\|f_b\|_{2l}\|f_c\|_{2l},
       \\ \|f\|_{2l}^2
          &\le (2l)^2(2a+1)\sum_b\|f_b\|_{2l}^2 .
 \end{aligned}
~~~

This works also when the two positions have the same sign in the relation. Iterate on the other places. At the leaves each nonempty sum is a single character. Thus $`\|f\|_{2l}^{2l}\le((2l)^2(2a+1))^{ml}P^l`$. On the other hand $`P^{2l}\le |lC|\|f\|_{2l}^{2l}`$ by Cauchy–Schwarz on the multiplicities in $lV$. This proves (5).

### A version entirely in the finite group

The same proof of (5) works for $`C\subseteq\mathbb F_p\setminus\{0\}`$ and any $m$ translation-invariant metrics on the additive group, using the base-two log bins of the distances to zero. In fact the triangle inequality bounds the largest distance in a signed zero sum by the sum of the others. Character orthogonality is just a finite average. For example one can use the distances $`\|a_i z/p\|_{\mathbb R/\mathbb Z}`$ to zero for any nonzero frequencies $`a_i`$.

Consequently, for $A$ the ordinary subset sums at **any** prime and $`S=\ln|A|`$, the log number of joint profiles on $`(A-A)\setminus\{0\}`$ is

~~~math
                      O\big(m\ln(2+S/m)\big).
~~~

Indeed $l A$ is contained in the sum of $`\lfloor\log_2 l\rfloor+1`$ binary dilates $2^j A$ by digit expansion, so $`\ln|l(A-A)|\le 2(1+\log_2 l)S`$. Take $l=\max(2,\lceil S/m\rceil)$ in (5). At retained inputs the analogous bound on $`D_h`$ uses $`b_h`$ in place of $S$ by (6) below, taking $`l=\max(2,\lceil b_h/m\rceil)`$ and using $`d\le b_h`$.

## Sizes of the overlaps and of their repeated sums

Let $\alpha$ be the retained lift in $K=\mathbb Q(\alpha)$, of degree $d$ and log Mahler measure $H$. Put

~~~math
           X=S-nH,\qquad Y_h=S-hH,\qquad
           R=d+\sqrt{dXsL}+Xs .
~~~

The [retained estimates](the-affine-minimum-at-logarithmic-precision.md#the-uniform-estimate) give

~~~math
    H\sim s,\qquad 0\lt X=o(S),\qquad
      d\le R\ll Xs^{1/3}/L,\qquad d\ln n=o(S).
~~~

Also $\ln X\ge\ln d\gg s^{-1/3}L$ for large lengths by the [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution). Indeed $H\to0$ implies $d\to\infty$, and $\ln d\gg H^{-1/3}\ln\ln d$ first gives $\ln\ln d\gg L$.

Use $A(\alpha)$ for the length-$`n`$ binary sums in $K$. Reduction is injective on signed readings through length $2n$ since $`2nH+d\ln(4n)<\ln p`$. Thus $`D_h`$ lifts uniquely to

~~~math
          C_h=\big((A(\alpha)-A(\alpha))
              \cap\alpha^{-h}(A(\alpha)-A(\alpha))\big)\setminus\{0\}.
~~~

We have uniformly for $0\le h\le n$ and all integers $l\ge1$,

~~~math
        b_h=Y_h+o(X),\qquad
        \ln|l C_h|\le Y_h+O(R+d\ln(2l)).                             \tag{6}
~~~

For the lower bound take the intersection through **every** shift $0,\ldots,h$. Its log size is $S-hH+o(X)$ by the [full-shift count](the-affine-overlap-of-steps-from-the-growth-of-two-binary-words.md#retained-lengths-and-the-matching-lower-bound). Removing zero costs $o(1)$ since $`Y_h\ge X\to\infty`$.

For the upper bound, choose one representative $(a,b)$ in $A(\alpha)^2$ of each value $a+\alpha^h b$. Adjoining $`u\in lC_h`$ and sending it to $(a+\alpha^h u,b-u)$ is injective, since the sum recovers the representative. Both entries belong to translates of $(2l+1)A(\alpha)$ by complementation. By the [uniform volume comparison (3)](the-affine-minimum-at-logarithmic-precision.md#the-uniform-estimate) at the identity, their separate log sizes are $S+d\ln(2l+1)+O(R)$. The original sumset contains every length-$`(n+h)`$ binary reading because $h\le n$. Its log size is at least $S+hH-O(R)$ by the same comparison and the [Lewis volume increase](the-affine-overlap-of-steps-from-the-growth-of-two-binary-words.md#retained-lengths-and-the-matching-lower-bound). Indeed the log square root determinant of the Lewis matrix increases by at least $hH$ and differs from log volume by $O(d)$. This proves (6).

## Bounding the norms of the lifted elements

For $`z\in C_h`$ we claim

~~~math
              \ln|N_{K/\mathbb Q}z|\le Y_h+O(X+d\ln(2d)).            \tag{7}
~~~

For each conjugate $`\gamma_i`$ of $\alpha$ put $`\rho_i=\exp(-|\ln|\gamma_i||)`$, and let $`\theta_i`$ be its argument in turns. At a contracting or neutral embedding use the signed representation for $z$. At an expanding embedding use the signed representation for $\alpha^h z$ and divide by $`\gamma_i^h`$. Summing the geometric bounds gives

~~~math
            \ln|N_{K/\mathbb Q}z|
              \le (n-h)H+\sum_i\ln\min\{n,(1-\rho_i)^{-1}\},
~~~

with infinity allowed in the second entry of the minimum.

Write $`P_0`$ for the minimal polynomial of $\alpha$, $`E_{P_0}(n)`$ for the log volume of its first $n$ coefficient shifts less $nH$. We have $`E_{P_0}(n)\ll X`$ by the [retained lift estimate (3)](independent-binary-readings-at-many-powers-of-one-multiplier.md#the-cost-of-the-powered-factors). Let $\mu$ sum the Poisson probabilities with radii $`\rho_i`$ and angles $`\theta_i`$, using a point mass at radius one. Smooth $\mu$ by the Poisson kernel of radius $r=\exp(-4d/n)$ to get $\nu$. Its mass is $d$, and $0\le\nu\le d(1+r)/(1-r)\le d+n/2$. The [circle variational formula (2)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials) therefore gives

~~~math
      \frac12\sum_{l\ge1}\frac{|\widehat\nu(l)|^2}{l}
        \le\sum_{l\ge1}\frac{(r^l-r^{2l}/2)|\widehat\mu(l)|^2}{l}
        \le E_{P_0}(n)+d/2 .
~~~

For $`w_i=r\rho_i e^{2\pi\mathrm i\theta_i}`$ the sum on the left before the factor $1/2$ equals $`-\sum_{i,j}\ln|1-w_i\overline{w_j}|`$. The terms with $i\ne j$ contribute at least $-d\ln d$. In fact the product $`\prod_{i<j}|1-w_i\overline{w_j}|`$ on the closed polydisk is largest on the torus, by applying the maximum modulus principle in one variable at a time. For that variable conjugate the individual factors where necessary, preserving their moduli. On the torus the product is a Vandermonde modulus at most $d^{d/2}$ by Hadamard. Thus

~~~math
                \sum_i\ln\frac1{1-r^2\rho_i^2}\ll X+d\ln(2d).
~~~

Since $`1-r^2\rho_i^2\le 8d/n+2(1-\rho_i)`$, each geometric bound $`\min\{n,(1-\rho_i)^{-1}\}`$ is at most $`(8d+2)/(1-r^2\rho_i^2)`$. This proves (7).

## The factor count

Put $`Y=q^{-1}\sum_iY_{h_i}`$. For all $q\ge2$ with $q(Y+d\ln(2d))\le c' n$ for sufficiently small absolute $c'$, we will prove

~~~math
  \boxed{\displaystyle
    \ln\max_z r(z)\ll q\left(
            d\ln(2+Y/d)+
            \left(d+\frac{Y}{\ln Y}\right)\ln(2q)\right).}          \tag{8}
~~~

Indeed the proof of (7) bounds the product of the individual conjugate bounds, which are independent of the choice of element of $`C_h`$. Hence a nonzero difference of two products has log absolute norm $`O(q(Y+d\ln(2d)))<\ln p`$ by taking $c'$ small. Equality after reduction is equality in $K$.

We distinguish a set of small prime ideals in the maximal order of $K$.

* If $d\ge\sqrt Y$, take all prime ideals of norm at most $\sqrt d$. There are $O(d)$ by the [small-prime Vandermonde estimate (2)](../2026-12-16/products-after-arbitrary-translations-of-ordinary-binary-sums.md#small-prime-ideals-in-the-field-generated-by-a-unit).
* If $`d<\sqrt Y`$, take all prime ideals of norm at most $Y^{1/4}$. There are at most $dY^{1/4}\le Y^{3/4}$ by counting ideals over each rational prime.

Record the valuations there and the dyadic bins of all embedding moduli. The number of recorded coordinates is at most $M$ where $M\asymp d$ in the first case and $M\asymp Y^{3/4}$ in the second. In both cases $M=o(Y)$. Apply (5)–(6) separately to all $`C_{h_i}`$ with $l=\lceil Y/M\rceil$. The log number of choices of all profiles is at most

~~~math
              O\left(q M\ln(2+Y/M)\right)
                     \ll q\big(d\ln(2+Y/d)+Y/\ln Y\big).
~~~

Each remaining prime ideal has log norm at least $\tfrac14\ln Y$. The fixed product has log absolute norm $O(q(Y+d\ln(2d)))$ by (7). Thus the number of occurrences of remaining prime ideals with multiplicity is $O(q(Y/\ln Y+d))$, using $d\le Y$. Assign each occurrence to one of the $q$ factors. This determines each principal ideal since the small valuations have already been specified. For each factor the ratios to a fixed candidate are units with every embedding modulus at most two, by the dyadic bins. There are at most $5^d$ choices by packing in the maximum embedding norm, since distinct units have distance at least one. This gives (8).

Finally $Y\le S$ and $d\ln(2d)=o(S)$, so the stated range of (1) fits (8). By $d/Y\ll s^{1/3}/L$ and $\ln Y\gg s^{-1/3}L$ we have

~~~math
          d\ln(2+Y/d)\ll Ys^{1/3},\qquad
          d+Y/\ln Y\ll Ys^{1/3}/L .
~~~

As $\ln(2q)=O(L)$ in that range, (6) completes the proof.
