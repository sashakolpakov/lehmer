# Logarithmic occupation of bounded-doubling targets at every binary width

Let $p$ be prime, let $n=\lceil\log_2 p\rceil$, and let $x$ have order at least $n$ in $\mathbb F_p^\times$. Write $W_j=\sum_{i=0}^{j-1}B_i x^i$ for independent fair bits $B_i$. Fix $r\ge1$ and $b>0$. There is a constant $C_{r,b}$ such that for every translated progression $A$ of rank at most $r$ and parameter volume $L$,

~~~math
       C_{r,b}\ln(2L)\le j\le n
       \quad\Longrightarrow\quad \Pr(W_j\in A)\le j^{-b}.             \tag{1}
~~~

The sides have positive integer lengths and need not give distinct sums. In particular every nonempty target satisfying $|A+A|\le K|A|$ obeys

~~~math
                  \sum_{j=1}^n\Pr(W_j\in A)\le C_K\ln(2|A|).          \tag{2}
~~~

The constants also allow a different target at each time with the same cardinality and doubling bounds. Thus targets whose occupation divided by their logarithmic size tends to infinity must have doubling constants tending to infinity. The previous progression estimate treated the terminal width $n$. Here $j/\ln p$ may tend to zero. [Terminal-width inverse theorem](../2026-12-16/rare-interval-hits-force-exponential-subset-sum-growth-at-every-prime.md) · [Fixed-target occupation and its relation to binary growth](ordinary-subset-growth-from-low-rank-approximations-to-one-fiber-at-many-cuts.md)

## Recovering a low-degree unit at an intermediate width

Suppose (1) fails. There is a sequence with $j\to\infty$, $\ln(2L)=o(j)$ and hit probability at least $j^{-b}$. Throughout this sequence $\ln p\ge(j-1)\ln 2$. Write the progression as a translate of the sums of $u_t g_t$ with $0\le u_t<L_t$ and $\prod_t L_t=L$, adding sides of length one up to rank $r$.

Choose an inclusion-maximal sublist of the $j$ powers for which the sums of any two distinct binary words differ by an element outside $A-A$. If its length is $s$, at most one of its words can hit $A$ after freezing the remaining bits. Thus $s\le b\log_2 j$. Maximality puts every power in the signed span of the selected powers plus $A-A$. For an omitted site use a violating pair after adjoining it. The pair must differ at that site.

Put $v=s+r+1$ and $Q=p^{1/(3v)}$. For each scalar modulo $p$, read its multiples of the selected powers and of the generators as points of $\mathbb R/\mathbb Z$ after division by $p$. Partition each selected coordinate into $\lceil Q\rceil$ equal intervals and each generator coordinate into $\lceil L_t Q\rceil$. The number of product cells is at most $2^v Lp^{1/3}<p$ eventually. Subtract two scalars in the same cell. Their difference $\lambda$ is nonzero. The signed-span representation gives integer readings $y_i\equiv\lambda x^i\bmod p$ satisfying

~~~math
                   |y_i|\le vp/Q\le p\exp[-\ln p/(4v)]
                      \qquad(0\le i\lt j).                               \tag{3}
~~~

Here $v\ln(2v)=o(\ln p)$. Put $a=\lceil12v\rceil$. The integer matrix with rows $(y_i,\ldots,y_{i+a})$ for $0\le i<j-a$ has rank one modulo $p$. Each maximal square minor is divisible by $p^a$, by subtracting multiples of its first row from the others modulo $p$. By (3) its absolute value is at most $(a+1)!(p\exp[-\ln p/(4v)])^{a+1}<p^a$. All these minors vanish, giving a rational recurrence of order at most $a$.

Trim its zero end coefficients. The resulting recurrence extends a consecutive segment of at least $j-a$ readings to a two-sided rational sequence. Its primitive integral minimal annihilator $G$ has degree between one and $a$. Evaluating its relation on the agreement segment gives $G(x)=0\bmod p$. Set $k=\lfloor j/2\rfloor$. Every signed difference polynomial $D$ of width $k$ with $D(x)=0$ annihilates the same sequence. Indeed its first $a$ readings wholly inside the agreement segment are integers divisible by $p$, of magnitude at most $k\max_i|y_i|<p$. The resulting zeros propagate in both directions by the recurrence. Thus $G$ divides each such $D$ over $\mathbb Q$. [Recurrence construction at terminal width](../2026-12-16/rare-interval-hits-force-exponential-subset-sum-growth-at-every-prime.md#from-the-observed-words-to-a-marked-polynomial)

There is a nonzero $D$ of this kind. Otherwise conditioning on the last $j-k$ bits would bound the hit probability by $L2^{-k}<j^{-b}$. Choose a primitive irreducible factor $P$ of $G$ vanishing at $x$ modulo $p$. It divides a nonzero signed difference, so it is monic up to sign with unit constant term, since $x\ne0$ excludes the factor $T$. Every conjugate of a root $\alpha$ of $P$ has absolute value less than two by leading-term dominance. Its degree $d$ satisfies $d\le a=O_{r,b}(\ln j)$. A cyclotomic conductor $h$ would be a multiple of the order of $x$, so $h\ge j$. But $\varphi(h)\ge h/(1+\log_2 h)\gg j/\ln j$, since the $`i`$th distinct prime divisor is at least $i+1$. Hence $\alpha$ is a nontorsion unit for all sufficiently large $j$. Evaluation at $x$ induces a map $\mathbb Z[\alpha]\to\mathbb F_p$. All modular collisions through width $k$ are equalities at $\alpha$.

## The progression bounds the dimension of successful differences

Use only $m=\lfloor j/(\ln j)^2\rfloor$ initial bits. Fix the other digits in a way that preserves hit probability at least $j^{-b}$. Let $E\subset\mathbb Z[\alpha]$ be the endpoints of the successful width-$`m`$ words, evaluated at $\alpha$. Fix $z_0\in E$. For $d\ge4r$ the rational span of $E-z_0$ has dimension less than $q=\lceil3d/4\rceil$.

Indeed, otherwise take independent $w_1,\ldots,w_q$ from $E-z_0$. Each reduces to an element of $A-A$ with generator coefficients bounded by $L_t$ in absolute value. For a positive integer $T$ the sums $\sum_i c_i w_i$ with $0\le c_i\le T$ have at most $(3qT)^r L$ different integer coordinate readings on the generators. Taking

~~~math
                 T=\left\lceil (2(3q)^r L)^{1/(q-r)}\right\rceil
~~~

gives more coefficient vectors than readings. Subtraction gives a nonzero algebraic integer $w$ with zero reduction, using coefficients of magnitude at most $T$. Consequently $p$ divides its norm, for example by reducing the determinant of multiplication by $w$ on $\mathbb Z[\alpha]$. Each $w_i$ is a difference of width-$`m`$ words, so every conjugate has magnitude at most $m2^m$. Since $q-r\ge d/2$, the nonzero norm satisfies

~~~math
           \ln|N(w)|\le d\ln(qTm)+dm\ln 2
               \ll_r \ln(2L)+d\ln(2j)+dm=o(j)<\ln p .
~~~

This contradiction proves the dimension bound. The shortened block ensures $dm=o(j)$ even before any bound on the measure of $\alpha$.

The successful endpoints now lie in a rational affine subspace of codimension $l\ge d/4$ whenever $d\ge4r$. The probability that a width-$`m`$ native word hits any such subspace is at most

~~~math
                (C/\sqrt{t})^l,\qquad t=\lfloor m/d\rfloor.           \tag{4}
~~~

To see this, project rationally onto $l$ coordinates with the given direction as kernel, and clear denominators of the projected columns. Each block of $d$ consecutive powers spans $\mathbb Q(\alpha)$, so choose $l$ independent projected columns in each of $t$ disjoint blocks. Fourier inversion for an atom on $\mathbb Z^l$ bounds it by an integral of absolute cosines. Discard the other columns and apply Hölder across the $t$ blocks. In each block the $l$ independent integer columns induce a surjective map of the $l$-torus preserving Haar probability. Its factor is bounded using $`\int_0^1|\cos(\pi u)|^t\,du\le C/\sqrt{t}`$. This proves (4).

Since $\ln t=(1-o(1))\ln j$, the mass lower bound $j^{-b}$ bounds $l$, and hence $d$, in terms of $r,b$. There are only finitely many monic integer polynomials of these degrees with all roots of magnitude less than two, by the elementary symmetric coefficient bounds. Every nontorsion unit on this finite list has an expanding conjugate by Kronecker's theorem. Choose a single positive stride $u$ so that, for each polynomial on the list that occurs, some conjugate has $|\sigma\alpha|^u\ge2$. The powers at stride $u$ in the first $k$ positions then have distinct binary sums at $\alpha$, by leading-term dominance. Their sums stay distinct at $x$ because every modular collision lifts there. Conditioning on all other bits gives hit probability at most $L2^{-\lfloor k/u\rfloor}<j^{-b}$ eventually. This proves (1).

## Occupation for targets with bounded doubling

For $b=2$, summing (1) costs at most $C_{r,2}\ln(2L)+\sum_{j\ge1}j^{-2}$. If $|A+A|\le K|A|$, Green–Ruzsa puts $A$ inside a proper coset progression of rank at most $r_K$ and cardinality at most $F_K|A|$. If $F_K|A|\ge p$ then $n\ll_K\ln(2|A|)$ suffices. Otherwise the subgroup in this prime group is trivial and the progression has parameter volume at most $F_K|A|$. This gives (2). For general targets the missing assertion is an occupation bound with a constant independent of doubling. [Green–Ruzsa, Theorem 1.1](https://arxiv.org/pdf/math/0505198#page=2)
