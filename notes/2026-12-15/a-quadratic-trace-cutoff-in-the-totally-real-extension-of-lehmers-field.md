# A quadratic trace cutoff in the totally real extension of Lehmer's field

Let $\tau$ be Lehmer's Salem number, $s=\tau+\tau^{-1}$, $k=\mathbb Q(s)$, $K=\mathbb Q(\tau)$ and $T$ the field of totally real algebraic numbers. Use the real embedding with $\tau>1$. Let $\mu\in T(\tau)$ be a Perron algebraic integer with $1<\mu\le B=2^{1/4}$. Put $t=\mu+\mu^{-1}$ and $u=t^2-4$. Then

~~~math
 [k(u):k]\le2,\qquad \mathbb Q(t)=\mathbb Q(u),\qquad
 [K(\mu):K]\le4,\qquad [\mathbb Q(\mu):\mathbb Q]\le20 .
~~~

Thus $u$ has a monic linear or quadratic minimal polynomial over the integers of one explicit quintic field. The finite enumeration gives $\tau$ as the unique Perron integer in this interval in $T(\tau)$. [All linear and quadratic candidates](the-small-linear-and-quadratic-roots-over-lehmers-trace-field.md)

## Five intervals for the roots

The extension $T(\tau)/T$ has degree two since $s\in T$ and $\tau$ has nonreal conjugates. Write $\iota(\tau)=\tau^{-1}$. The algebraic integer $y=\mu\iota(\mu)$ lies in $T$ and has house at most $\mu^2<\sqrt2$. The endpoint $2^{1/4}$ has its negative as a conjugate, so $\mu<B$. A nonzero totally real algebraic integer of house less than $\sqrt2$ is $1$ or $-1$. In fact, every conjugate of either root of $X^2-yX+1$ has absolute value one, so Kronecker's theorem makes the root a root of unity. For orders $m\ge8$ the conjugate $2\cos(2\pi/m)$ is at least $\sqrt2$; for $m\le7$ the possibilities surviving the strict bound are $0,\pm1$. At a nonreal embedding of $K$, complex conjugation acts as $\iota$ on the image of $T(\tau)$ because it fixes the totally real coefficients. The corresponding conjugate of $y$ is positive, giving $y=1$. [The norm argument for one Salem field](the-first-two-perron-numbers-in-the-field-of-lehmers-salem-number.md)

It follows that $\mu$ is a unit, $u\in T$ is integral and its conjugates over the distinguished embedding of $k$ lie in $[0,w]$, where $w=(B-B^{-1})^2$. Here both possibilities for the image of $\tau$ are real. Each image of $\mu$ is real and of absolute value between $B^{-1}$ and $B$, since its reciprocal is also a conjugate. At the four other embeddings of $k$, the images of $\tau$ are nonreal, so the images of $\mu$ have absolute value one and those of $u$ lie in $[-4,0]$.

The quintic $g(X)=X^5+X^4-5X^3-5X^2+4X+3$ is the minimal polynomial of $s$ and has discriminant $36497$. These facts follow from $X^5g(X+X^{-1})$ being the minimal polynomial of $\tau$ and the resultant of $g$ with $g'$. In particular $`|\mathop{\mathrm{disc}}(k)|\le36497`$. At the stated ceiling $w/4=(3\sqrt2-4)/8<31/1000$, as is verified by squaring.

## The discriminant bound

Let $V_h$ be the largest squared Vandermonde product of $h$ points in an interval of length four. One has

~~~math
               V_3=256,\qquad V_4=\frac{4096^2}{25^2\cdot5},\qquad V_5=\frac{115964116992}{823543}.
~~~

On $[-2,2]$ the outer two points of a maximizing configuration must be the two endpoints, since moving them outwards increases all affected distances. With the endpoints fixed, the logarithm of the Vandermonde product is strictly concave on the open simplex of ordered inner points. Each term is a logarithm of a positive affine function, and the distances to the left endpoint already give a negative definite Hessian. The maximizer is therefore unique and reflection symmetry fixes it. For three points the remaining point is the midpoint. For four points write the inner pair as $\pm b$. The unsquared product $8b(4-b^2)^2$ is maximized at $b^2=4/5$. For five points the inner points are $0,\pm b$. The product $32b^3(4-b^2)^2$ is maximized at $b^2=12/7$. Substitution gives the displayed values.

Let $n=[k(u):k]$ and $\Delta\in\mathcal O_k$ be the discriminant of its minimal polynomial. For $2\le h\le n$, bound each $h$-point squared Vandermonde at every embedding. An interval of length $w$ contributes the extra factor $(w/4)^{h(h-1)}$. Each pair of roots occurs in exactly $\binom{n-2}{h-2}$ subsets, so multiplication over all subsets and all five embeddings gives

~~~math
  1\le |N_{k/\mathbb Q}\Delta|
  \le\left[V_h^5(w/4)^{h(h-1)}\right]^{n(n-1)/(h(h-1))}.
~~~

It suffices to use $q=31/1000$. The rational comparisons are

~~~math
     V_5^5 q^{20}<1,\qquad V_4^5 q^{12}<4,\qquad V_3^5 q^6<976 .
~~~

If $n\ge5$, take $h=5$ to get a nonzero integer norm strictly less than one. For $n=4$ or $3$ take $h=n$. The relative field discriminant divides the discriminant of the relative power basis. The absolute discriminant of the totally real field $k(u)$ of degree $5n$ would therefore be bounded by $36497^4\cdot4<14^{20}$ or $36497^3\cdot976<14^{15}$, respectively. Every totally real number field of degree at least eleven has root discriminant greater than $14.083$ unconditionally. This excludes both degrees. [Voight, Section 1.1](https://arxiv.org/pdf/0802.0194#page=2)

Finally $-t$ cannot be a conjugate of $t$, since an embedding with that image would take $\mu$ to $-\mu$ or $-\mu^{-1}$. In the latter case reciprocity also makes $-\mu$ a conjugate, violating strict Perron dominance. Consequently $\mathbb Q(t)=\mathbb Q(t^2)=\mathbb Q(u)$. Adjoining a root of $X^2-tX+1$ costs at most a factor two in degree. This gives both bounds for $\mu$.

In fact $k\subseteq\mathbb Q(t)$. An absolute Galois automorphism fixing $t>2$ sends $\mu$ to one of the two real roots $\mu,\mu^{-1}$, off the unit circle. Its image of $\tau$ must therefore be real, so it fixes $s$. Also the involution gives $[\mathbb Q(\mu):\mathbb Q(t)]=2$. Thus $[\mathbb Q(\mu):\mathbb Q]=10[k(u):k]$. The field condition is substantive. For instance the degree-18 Salem number $1.188368147\ldots$ lies in the same numerical interval, and its degree excludes it from $T(\tau)$. [Degree-18 polynomial and certified roots](../2026-12-14/the-degree-generating-polynomial-for-pisot-shifts-at-least-three.md)

## A bound uniform over Salem fields of bounded degree

Fix an integer $a\ge2$. Allow an arbitrary Salem number $\sigma$ of degree $2b\le2a$, even if no finite list of these fields is specified. For every Perron algebraic integer $1<\mu\le2^{1/4}$ with a positive power in $T(\sigma)$ one has

~~~math
             [\mathbb Q(\mu):\mathbb Q]<2a^2\lceil\log_2(2a)\rceil .
~~~

Indeed $\mu$ generates the same field as each positive power. Repeat the norm argument above over $k'=\mathbb Q(\sigma+\sigma^{-1})$. Its $b$ embeddings give one interval of length $w$ and $b-1$ intervals of length four for the relative conjugates of $u$. On $[-2,2]$ the monic polynomials $2T_j(X/2)$, $j\ge1$, have supremum two. Using them with the initial column one in place of the power columns, Hadamard gives $V_n\le n^n4^{n-1}$ for the squared Vandermonde. With $n=[k'(u):k']\ge2$, the discriminant bound therefore gives

~~~math
      1\le(n^n4^{n-1})^b(w/4)^{n(n-1)},\qquad
      5(n-1)\lt b\log_2(4n),
~~~

since $w/4<1/32$. Put $l=\lceil\log_2(2b)\rceil$. At $n=bl$ the right side is at most $2bl$, since $\log_2 b\le l-1$ and $\log_2 l\le l-1$, whereas $5(bl-1)>2bl$. Beyond this point $5(n-1)-b\log_2(4n)$ increases by differentiation. Thus $n<bl$, and the quadratic reconstruction from $u$ puts $[\mathbb Q(\mu):\mathbb Q]\le2bn$. This proves the claim for all the fields at once.

For Mahler values this yields a source degree cutoff depending only on $a$ by the theorem of Dixon and Dubickas. Taking the minimum over the finite larger list of all nontorsion units through that cutoff gives a positive margin on the entire class. The argument supplies a separate cutoff for each $a$. A bound as $a$ increases is still required to cover Salem fields of unrestricted degree. [From the degree of a measure to a source cutoff](when-a-recurrence-for-record-measures-gives-an-exact-last-degree.md#an-explicit-last-source-degree)
