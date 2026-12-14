# The first dyadic coefficient error at shift two

Let $P$ be a nonreciprocal Pisot minimal polynomial with real root $\theta>1$, and let $`f=\mathop{\mathrm{sgn}}(P(0))P/P^*=\sum_{j\ge0}u_jz^j`$. Suppose that $u_j=2^j$ for $0\le j<n$ and $u_n\ne2^n$. Write $\delta=u_n-2^n$. For $n\ge18$, a noncyclotomic output of the normalized shift-two host $`X^2P+\mathop{\mathrm{sgn}}(P(0))P^*`$ forces $\delta=\pm1$.

**There are absolute constants $c>0$ and $n_0$ with the following stronger property.** For $n\ge n_0$ and $\delta=\pm1$, the coefficients from degree $n$ through $n+\lfloor cn\rfloor$ in $(1-2z)^2f$ agree exactly with those of

~~~math
 z^n(1-z)^2(\delta+\varepsilon z^a)
 \qquad (a\ge1,\quad \varepsilon\in\{-1,0,1\}).
~~~

This conclusion holds for every Pisot seed with the specified prefix. The proof gives an explicit complementary bound on the longer interval from $n$ to $2n-10$, where the sum of the squares of all coefficients is at most 36. The positive constant $c$ arises by compactness.

## Why the dyadic prefix occurs

Suppose distinct Pisot seeds tend to two and their normalized shift-two outputs are greater than one and tend to one. Boyd's compactness theorem for the normalized rational functions gives subsequential limits in the derived set. Their pole is $1/2$, so each has form $A/(1-2z)$ for $A\in\mathbb Z[z]$, $A(0)\ge1$, and $|A(z)|\le|1-2z|$ on the unit circle, with strict inequality off a finite set. The limiting polynomial $H=1-2z+z^2A$ has no interior zero by convergence away from the pole. Indeed the approximating equation $1+z^2 f(z)=0$ has only the inverse of the output in the disk, and $H(1/2)\ne0$ because the fraction is reduced. Thus $H(x)>0$ for $0\le x<1$. The circle bound at one gives $H(1)=0$ and $A(1)=1$. In particular $H'(1)=A'(1)\le0$. [Boyd, 1978, §§2, 4–5](https://doi.org/10.1090/S0025-5718-1978-0491587-8) · [Characterization of the derived set, Boyd and Mauldin](https://sites.math.unt.edu/~mauldin/papers/no95.pdf#page=2)

Parseval gives $\sum a_j^2<5$ for $A=\sum a_jz^j$. Together with $A(1)=1$ this gives $A=1$ or $A=1+z^u-z^v$ with distinct positive $u,v$. In the latter case $A'(1)\le0$ requires $u<v$. The coefficient of $t^2$ in $|1-2e^{it}|^2-|A(e^{it})|^2$ is $2+2v(u-v)<0$, violating the circle bound near zero. The unique limit is $f_0=1/(1-2z)$. Convergence of its integer Taylor coefficients forces the first discrepancy index $n$ to tend to infinity.

## The two discrepancies of magnitude two

Use Boyd's lower and upper extremal polynomials $D_n^-,D_n^+$, normalized with leading coefficient $-1,+1$. For a dyadic prefix and $n\ge3$ their formulas are

~~~math
 D_n^-=\sum_{j=0}^{n-1}z^j-z^n,\qquad
 D_n^+=\sum_{j=0}^{n-2}\left(1-\frac{2j}{n-2}\right)z^j
       -\left(1+\frac2{n-2}\right)z^{n-1}+z^n .
~~~

Indeed $`(1-2z)D_n^\pm\mp (D_n^\pm)^*`$ vanishes through degree $n-1$, as the prefix requires. Its coefficient at $n$ is the deviation of the next extremal Taylor coefficient from $2^n$. The exact interval for $\delta$ is $`[-2,\,2+4/(n-2)]`$. [Boyd's extremal recurrence and interval-width identity, equations (1)–(8)](https://doi.org/10.1090/S0025-5718-1978-0491587-8)

* At $\delta=-2$ equality at the lower endpoint gives $P=-D_n^-$. Since $(X-1)P=X^{n+1}-2X^n+1$, its normalized shift-two host is $(X-1)(X^{n+1}+1)$.
* At $\delta=+2$, Boyd's identity gives next interval width $16/(n-1)<1$ for $n\ge18$. All subsequent widths are no larger, so there is at most one continuation. The polynomial $P=X^{n+1}-2X^n-1$ supplies it through the fraction $(1-z^n(z-2))/(1-2z-z^{n+1})$. Its only exterior root is positive and greater than two, by Rouché and a limit from $X^n(X-2)-v$ with $v\uparrow1$. It has no circle root since $|z-2|=1$ on the unit circle only at one. Since any other irreducible factor would be cyclotomic, $P$ is irreducible. Its normalized shift-two host is $(X-1)^2(X^{n+1}-1)$.

For $\delta=\pm1$, the next discrepancy $e=u_{n+1}-2u_n$ is bounded below by $-3/2$. Substituting the displayed polynomials in Boyd's recurrences (4)–(5) gives upper bounds $(3n-1)/(2(n-1))$ at $\delta=-1$ and $3(n+5)/(2(n-1))$ at $\delta=+1$. Consequently $`e\in\{-1,0,1\}`$ for $n\ge20$. The opposite host sign always has an exterior root at least $\theta$ in this regime. [Host sign argument](the-exact-shift-two-minimum-for-regular-pisot-seeds.md#removing-the-two-unbounded-parameters)

## An explicit bound through degree $2n-10$

Let $h=(1-\theta z)f$. This function is holomorphic in the disk. Since $|f|=1$ on its boundary, Parseval gives $`\|h\|_2^2=1+\theta^2`$, where the norm is with respect to normalized arclength. Its constant coefficient is one. On the initial prefix $h_j=(2-\theta)2^{j-1}$ for $1\le j<n$, so

~~~math
 (\theta-2)^2(4^{n-1}-1)/3\le\theta^2.
~~~

For $n\ge20$ this implies $|\theta-2|\le7\cdot2^{-n}$, $1.99999<\theta<2.00001$ and $\theta^{2n}\le4^n\exp(7n/2^n)<1.001\cdot4^n$. Let $d_j$ denote the coefficient of $z^j$ in $(1-2z)^2 f$ and use

~~~math
 (1-2z)^2f=(1+(\theta-4)z)h+(\theta-2)^2z^2f .
~~~

On $n\le j\le 2n-10$, the first term has coefficient norm at most $(5-\theta)\theta<6.00002$ because only positive-index coefficients of $h$ occur. From $f=h/(1-\theta z)$, Cauchy–Schwarz gives $|u_j|\le\theta^j\sqrt{(1+\theta^2)/(1-\theta^{-2})}<3\theta^j$. Thus the second term on that interval has norm at most

~~~math
 (\theta-2)^2\frac{3\theta^{2n-12}}{\sqrt{1-\theta^{-2}}}
 < \frac{49\cdot3.5\cdot1.001}{1.99999^{12}}<0.043 .
~~~

The total norm is less than $\sqrt{37}$. Integrality yields $\sum_{j=n}^{2n-10}d_j^2\le36$.

## Rigidity on a positive fraction of the row

Suppose the stated positive-fraction result fails. Taking $c=1/k$ and discarding finitely many seeds at each step gives a sequence with $n=n_k\to\infty$ and a bad window of length $L_k=o(n_k)$. Pass to subsequences throughout. There are at most 36 nonzero coefficients $d_{n+j}$ for $0\le j\le n-10$. Order their offsets and fix their number and integer values. For each position arrange that $j/n$ converges. Every offset in the bad window has limit ratio zero.

Let $G$ be the group generated by the constant sequence $1$ and these finitely many zero-ratio offset sequences, modulo eventual equality. By taking a diagonal subsequence, arrange that each integral combination of the generators is either zero throughout a tail or has a fixed strict sign there. The group is free abelian of finite rank, ordered by eventual sign. Every element is $o(n)$. The constant sequence $1$ is primitive because an integer sequence whose multiple is constant must itself be constant. Hence a basis for $G$ can start with $1$. Identify its character torus $\widehat G$ using that basis, with $z$ the character of the first basis element. For $g\in G$ denote its character by $Z^g$.

On the unit circle put $B_a(w)=(w-a)/(1-aw)$, $a=1/\theta$, and $s_k=B_a f$. These functions are analytic with boundary absolute value one. Let $s_0=-1/(2-z)=B_{1/2}(z)f_0(z)$. The dyadic prefix and the bound on $\theta-2$ give $s_k\to s_0$ locally in the disk. For example, the estimate $|u_j|<3\theta^j$ gives convergence on a fixed disk around zero, and boundedness of the $s_k$ extends it by normal families. Write $d\sigma(w)$ for normalized arclength on the unit circle.

Map $w$ to the point of $\widehat G\times\mathbb T$ whose character at $(g,b)$ is $w^{g(k)+bn_k}$. The images of $d\sigma$ tend to Haar measure. Each nontrivial character has integral zero eventually, since a nonzero $g$ is eventually nonzero and $g=o(n)$. The choice of subsequence also ensures that a nonconstant $g$ tends to positive or negative infinity, by comparison with every constant integer. Along a subsequence, the images of $`s_k\,d\sigma`$ converge weakly to $S$ times Haar measure with $|S|\le1$. Considering Fourier coefficients in the last variable $y$, the negative indices vanish by analyticity of $s_k$. Its constant coefficient in $y$ is precisely $s_0(z)$: for constant $g$ this is local convergence, and for a nonconstant $g=o(n)$ the coefficient tends to zero as shown below. Hence for almost every point of $\widehat G$, the bounded function in $y$ is the boundary value of a disk map taking value $s_0(z)$ at zero. Its first coefficient $G_1$ satisfies $|G_1|\le1-|s_0(z)|^2$ by Schwarz–Pick.

To verify the constant and first coefficients, subtract the simple pole of $f$. Write $f=M/(1-\theta w)+A$ with $A$ analytic in the closed disk. The bound $|s_k(a)|\le1$ gives $|M|\le(1-a^2)/a$. On the circle the pole term $1/(1-\theta w)$ has only negative Fourier indices. Therefore, for $j\ge2$, the $`j`$th boundary Fourier coefficient of $(1-2w)^2 f$ differs from its Taylor coefficient $d_j$ by precisely $-M\theta^{j-2}(\theta-2)^2$. This correction tends to zero whenever $j=o(n)$ or $j=n+o(n)$. For negative indices tending to $-\infty$, the pole's Fourier coefficients tend to zero uniformly, and the analytic term contributes zero. At positive $j\to\infty$ with $j=o(n)$ the Taylor coefficient $d_j$ is zero by the dyadic prefix. Consequently the only nonzero limiting coefficients at scale $g(k)$ are at constant indices; multiplying by the smooth factor $B_{1/2}(w)/(1-2w)^2$ recovers the assertion for $s_k$. Replacing $B_{1/2}$ by $B_a$ here costs $o(1)$ uniformly on the circle.

At indices $n+g(k)$, the same reasoning identifies the first coefficient in $y$ of $(1-2z)^2 S/B_{1/2}(z)$ with the Laurent polynomial

~~~math
 D(Z)=\sum_{j/n\to0} d_{n+j}\,Z^{[j]}\quad\hbox{on }\widehat G ,
~~~

where $[j]$ is the group element of the offset sequence. In fact $g<0$ gives a Taylor coefficient inside the dyadic prefix. If $g\ge0$, it gives a nonzero coefficient only when $g$ equals one of the recorded offsets. The bounded smooth multipliers in these Fourier identifications can equally be approximated uniformly by trigonometric polynomials in the base variable. We have proved

~~~math
 |D(Z)|\le |1-2z|^2(1-|s_0(z)|^2)
          =|1-2z|^2-1=2|1-z|^2.
~~~

By continuity the inequality holds on the entire torus. Both $D$ and its first derivative in $z$ vanish at $z=1$ for every choice of the other coordinates. Laurent polynomial division therefore gives $D=(1-z)^2E$ with $E\in\mathbb Z[G]$ and $|E|\le2$. In the eventual order on $G$, the smallest exponent of $D$ is zero and its coefficient is $\delta$. Since $(1-z)^2$ has least exponent zero with coefficient one, the same is true of $E$ with coefficient $\delta$.

Parseval gives squared coefficient sum at most four for $E$. Equality would imply constant absolute value two. A Laurent polynomial of constant absolute value is a monomial, since the difference between its largest and smallest exponents gives a unique extreme term of its squared absolute value. Thus $E$ has at most three coefficients, all $\pm1$. Three terms are impossible. If their three differences are distinct up to sign, the fourth moment is $3^2+2\cdot3=15$, while $|E|\le2$ gives an upper bound of $4\cdot3=12$. Otherwise the exponents form an arithmetic progression. Ignoring one monomial, $E$ is $a+bw+cw^2$ for $`a,b,c\in\{-1,1\}`$ as $w$ runs over the circle. Equal end signs give absolute value three at $1$ or $-1$. Opposite end signs give absolute value $\sqrt5$ at $i$.

It follows that $E=\delta$ or $E=\delta+\varepsilon Z^g$ for a positive $g\in G$ and $\varepsilon=\pm1$. Evaluating this finite coefficient identity on the integer sequences gives exactly the asserted pattern at every zero-ratio offset for all sufficiently large $k$. The finitely many other recorded offsets have positive limiting ratios and hence lie outside $L_k$. This contradicts the choice of the bad windows.

For seeds giving an exterior root, the additional positive matrix in the next section controls later coefficients. Its integer entries together with a forbidden principal submatrix theorem give a uniform cutoff on the initial matching prefix. [Finite cutoff proof](a-finite-prefix-cutoff-for-all-pisot-shifts-of-order-two.md)

## Integer second differences on every fixed multiple of the first deviation length

Suppose the normalized host has an exterior root $\tau>1$. Put $k=n+1$, $\eta=\tau+\tau^{-1}-2$, and define the integer coefficients $m_j$ and their second differences by

~~~math
 (1+z^2 f)^{-1}=\sum_{j\ge0}m_jz^j,\qquad
 m_{-j}=m_j,\qquad b_j=2m_j-m_{j-1}-m_{j+1}.
~~~

Then $m_0=1$, $m_1=0$, $b_j=0$ for $1\le j<k$ and $b_k=\delta$. Fix any real $A\ge1$. For all sufficiently large $k$ in terms of $A$, each interval of $k$ consecutive indices in $[1,Ak]$ contains at most 144 nonzero $b_j$, all in $`\{-2,-1,1,2\}`$. Moreover there is a constant $c_A>0$ such that an interval of length $c_Ak$ in this range contains at most two. If it contains a coefficient of absolute value two, it contains only one. This restricts all the indicated coefficients for seeds with a genuine exterior root.

The [positive matrix and dyadic prefix estimate](the-only-coefficient-prefix-that-can-close-the-shift-two-gap.md#a-positive-matrix-at-a-finite-exterior-root) give $\eta k^2\le8$ for $k\ge19$ and an even positive circle measure $\mu$ with Fourier coefficients $v_j=b_j+\eta m_j$. In particular $v_0=2+\eta\le3$ and $v_j=\eta(1-j)$ for $1\le j<k$. The Gram matrix of $1,z,\ldots,z^{k-1}$ in $L^2(\mu)$ has operator norm at most 12 by its absolute row sums. Applying the adjoint of the map from coefficient vectors to these polynomials to a single character gives, for *every* interval $I$ of $k$ consecutive integers,

~~~math
             \sum_{j\in I}|v_j|^2\le 12v_0\le36.
~~~

It follows that $\sum_{1\le j\le Ak}|v_j|=O_A(\sqrt k)$. To recover $m_j$, solve $m_{j+1}=(2+\eta)m_j-m_{j-1}-v_j$. The response to a unit input after $t$ steps is bounded in absolute value by $t\tau^{t-1}$, by expanding $(\tau^t-\tau^{-t})/(\tau-\tau^{-1})$ as a finite geometric sum. Since $\log\tau\le\sqrt\eta$, this is $O_A(k)$ through $Ak$ steps, and the initial conditions contribute the same bound. Hence $m_j=O_A(k^{3/2})$. Uniformly in this range, $|v_j-b_j|=O_A(k^{-1/2})$. Each nonzero integer $b_j$ thus uses at least $1/4$ in the sum of squared Fourier coefficients once $k$ is large. This proves the stated count of 144, and $|v_j|\le2+\eta$ gives $|b_j|\le2$. The integer recurrence has the exact solution

~~~math
           m_j=1-j-\sum_{i=1}^{j-1}(j-i)b_i \qquad (j\ge1).
~~~

There are $O(A+1)$ indices with $b_i\ne0$ through $Ak$, so $m_j=O_A(k)$ and $v_j-b_j=O_A(1/k)$.

For the shorter interval claim, suppose that along a sequence $k\to\infty$ some intervals of length $o(k)$ fail it. Record the nonzero $b_j$ for $|j|\le(A+1)k$, including $b_0=2$. Their number is bounded in terms of $A$. On a subsequence every position divided by $k$ converges. The offending indices belong to a single group with the same limit. Its diameter is $o(k)$, and all other groups are a distance at least a positive multiple of $k$ away. Center at a member $j_0$ of this group in the offending interval. Choose integers $H\to\infty$ with $H=o(k)$ and group diameter $o(H)$.

Convolving the modulated measure $z^{-j_0}\mu$ with the Fejér kernel of order $H$ gives a Laurent polynomial with coefficient $(1-|r|/H)v_{j_0+r}$ at each $|r|<H$, using the convention $`\widehat\mu(j)=\int z^{-j}\,d\mu`$. Its absolute value is pointwise at most the convolution of the same nonnegative kernel with $\mu$. By the first $H$ known coefficients of $\mu$, the latter is bounded by $2+O(\eta H^2+\eta)=2+o(1)$. The modulated polynomial differs uniformly by $o(1)$ from

~~~math
 B(z)=\sum_{j\text{ in the group}}b_j z^{j-j_0}.
~~~

Indeed the summed errors from $v_j-b_j$ are $O_A(H/k)$, and the taper differs from one by $o(1)$ on the bounded number of terms in the group. Thus $`\|B\|_\infty\le2+o(1)`$. If $B$ has at least two terms, let $b_-,b_+$ be its two extreme coefficients. The nonnegative trigonometric polynomial $`\|B\|_\infty^2-|B|^2`$ has outermost Fourier coefficient of absolute value $|b_-b_+|$. Fejér–Riesz and the arithmetic-geometric mean inequality applied to the first and last coefficients of its factor show that the constant coefficient is at least $2|b_-b_+|$. Consequently

~~~math
                 \|B\|_\infty^2\ge\sum_{j\text{ in the group}} b_j^2+2|b_-b_+|.
~~~

Three nonzero terms force the right side to be at least five. Two terms with one of absolute value two give at least nine. Both contradict the upper bound. Failure of every positive $c_A$ would produce the sequence of offending intervals just excluded, by taking $c_A=1/l$ and $k\ge l$ at the $`l`$th step.
