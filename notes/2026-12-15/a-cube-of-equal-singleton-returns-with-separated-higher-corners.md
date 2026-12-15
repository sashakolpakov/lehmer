# A cube of equal singleton returns with separated higher corners

For an odd prime $p$ and $x\in\mathbb F_p^\times$, assign to each word $w\in\mathbb F_2^n$ the ordinary sum $f(w)=\sum_{i=0}^{n-1}w_i x^i$, reading the bits as integers. Let $A$ be any largest fiber, with common sum $y$, and fix any individual word $a\in A$. Write $\oplus$ for addition of words and put

~~~math
 \eta^2=|A|^{-3}\#\{(b,c,d,e)\in A^4:b\oplus c=d\oplus e\}.
~~~

**Finite statement.** If $k\ge3$ and $4^k\eta<1$, there are $b_1,\ldots,b_k\in A$ such that the words

~~~math
 W_S=a\oplus\bigoplus_{i\in S}(a\oplus b_i),\qquad S\subseteq\{1,\ldots,k\},
~~~

form an embedded affine cube. Its corners of sum $y$ are exactly the empty set and the $k$ singletons. Whenever $f(W_S)=f(W_T)$, both $|S\setminus T|$ and $|T\setminus S|$ are at most one. In particular at least $2^k/(k+1)$ distinct ordinary sums occur on this one cube.

**Proof.** Choose the $b_i$ independently and uniformly in $A$. Write $F_t=f^{-1}(t)$ and let $\nu(h)$ count ordered representations of $h$ as the XOR of two words from $A$. For independent uniform $B,C\in A$, every fixed word $w$ and every residue $t$, Cauchy–Schwarz gives

~~~math
 \Pr[f(w\oplus B\oplus C)=t]
 \le\frac{(\sum_h\nu(h)^2)^{1/2}|F_t|^{1/2}}{|A|^2}\le\eta.
~~~

If $|S\setminus T|\ge2$, condition on every generator except two indexed by $S\setminus T$. Now $W_T$ is fixed and $W_S=w\oplus B\oplus C$. Interchanging $S,T$ covers the other case. A union bound over ordered pairs of corners gives failure probability at most $4^k\eta$. On success the sum of every corner of size at least two differs from $y$. A dependence among two or more directions would put such a corner at $a$. A zero direction would place a two-element corner at another singleton. This proves injectivity.

The indices in any one fiber have pairwise Hamming distance at most two. Translate one index to the empty set by symmetric difference. The two-element members of the translated family pairwise intersect. If there are at least two of them they form a star or a triangle, and every singleton must belong to all of them. A star therefore gives at most $1+1+(k-1)=k+1$ members, and a triangle at most four. With at most one two-element member the same bound follows by counting its possible singletons, or all singletons if there is no pair. The fiber at $y$ attains $k+1$.

## Masks and their complements at all interval lengths

Let $r=\ln(2^n/|A|)$, and choose $0<\delta<1-4^k\eta$. The same cube can be chosen so that for every two distinct nonempty corners $S,T$, every interval of positions or its complement $I$, and every $`v\in\{0,1\}^2`$, the number $N_I(v)$ of sites of $I$ where $(W_S\oplus a,W_T\oplus a)$ has pattern $v$ satisfies

~~~math
 \left|N_I(v)-\frac{|I|}{4}\right|
 \le\sqrt{\frac{|I|}{2}
     \left(2r+k\ln4+\ln\!\frac{16(n+1)^2}{\delta}\right)}.
~~~

Indeed, the two distinct nonzero incidence rows $1_S,1_T$ are independent over $\mathbb F_2$. Select two columns on which they have rank two and fix all generators except those two. With the latter words temporarily sampled uniformly on the entire word space, the two difference words are independent uniform words. The pattern count on a fixed $I$ has the binomial law with parameters $|I|,1/4$. Conditioning both generators to lie in $A$ costs at most $e^{2r}$ in probability. Hoeffding's two-sided bound and a union bound over four patterns, at most $4^k$ corner pairs and at most $2(n+1)^2$ sets $I$ give total failure probability at most $\delta$. Combining the two failure bounds proves simultaneous existence.

## Consequence for short sums

Put $E=-\ln\sum_t(|F_t|/2^n)^2$. Peak maximality gives $r\le E$. For geometric lists along any sequence with $E\to\infty$ and $E=o(n)$, the existing energy bound gives $\eta\le e^{-c_0 E/2}$ for an absolute $c_0>0$. Thus one may take $k=\lfloor c E\rfloor$ with any $0<c<c_0/(2\ln4)$ and, eventually, $\delta=1/2$. All four patterns then have density $1/4+o(1)$ uniformly on the specified sets of size much larger than $E+\ln n$. [Binary fiber energy, inequality (4)](../../research/lehmer-mahler-measure/how-much-binary-endpoint-information-survives-parity-constraints.md#additive-energy-inside-each-large-word-fiber)

For distinct directions $1,x,\ldots,x^{n-1}$, a maximal sublist with distinct subset sums has length $m\ge\log_3 n$. Indeed its signed sums cover every original direction by maximality, and there are at most $3^m$ signed sums. Conditioning off this sublist bounds every atom by $2^{-m}$, so $E\ge m\ln2$. If the support grows subexponentially as $n\to\infty$, then $E\le\ln|f(\mathbb F_2^n)|=o(n)$ as well. Such a sequence must therefore exhibit the cubes above at every word in every largest fiber. Their guaranteed dimension scales with $E$. Obtaining a dimension proportional to $n$ would give exponential support by the finite statement's corner count.
