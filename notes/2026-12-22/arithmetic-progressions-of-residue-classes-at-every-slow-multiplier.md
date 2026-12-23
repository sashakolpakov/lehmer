# Arithmetic progressions of residue classes at every slow multiplier

## Ordinary sums and collisions between rows

For a prime $p$, set $`n=\lceil\log_2p\rceil`$. Take $`x\in\mathbb F_p^\times`$ of order at least $n$. On any nonempty $I\subseteq[0,n)\cap\mathbb Z$ use the ordinary sumset, largest fiber and full growth rate

~~~math
 \begin{aligned}
   Y_I&=\left\{\sum_{i\in I}\xi_i x^i:\xi_i\in\{0,1\}\right\},
   &B_I&=\max_{y\in\mathbb F_p}
         \#\left\{\xi\in\{0,1\}^I:\sum_{i\in I}\xi_i x^i=y\right\},
   \\ g&=\frac{\ln |Y_{[0,n)}|}{n}.
 \end{aligned}
~~~

For a stride $q$ write $`I_r=\{i\in I:i\equiv r\bmod q\}`$. Count the largest number of ways to add **row values** to get a specified sum,

~~~math
 R_I(q)=\max_y\#\left\{(y_r)_r\in\prod_r Y_{I_r}:
                                      \sum_r y_r=y\right\}.
~~~

Ignore empty rows. Then $`R_I(q)\le B_I`$ and

~~~math
  \frac{\prod_r |Y_{I_r}|}{R_I(q)}\le |Y_I|\le\prod_r |Y_{I_r}|,
 \qquad \prod_r B_{I_r}\le B_I\le R_I(q)\prod_r B_{I_r}.
~~~

Indeed one may first choose the row values and then the words giving those values.

**Theorem.** There are absolute $`g_0,c,C>0`$ with the following properties for $`g\le g_0`$ and sufficiently large $n$. Take **every prime** $(\ln n)^4\le q\le n$. Choose $k\ge1$ independent uniform steps $`a_i\bmod q`$ and consider the map

~~~math
        e\longmapsto e\cdot a\bmod q,\qquad e\in\{0,\ldots,D\}^k.
~~~

For a fixed $k$ there are $`\gamma_k,C_k>0`$. For an integer $D\ge1$ and real $v\ge1$ with

~~~math
          D+v\le q^{\gamma_k},\qquad v\le T=c\ln(1/g)/g ,
~~~

outside probability at most $`(2+D+v)^{C_k}/q`$, the map is injective and

~~~math
        \boxed{\displaystyle
       \frac{\ln R_I(q)}{|I|}\le C e^{-v}}                            \tag{1}
~~~

simultaneously for every translate of its image and every nonempty $I$ supported on those classes. In particular the positions may be erased after seeing the entire sample.

There is one integer $s$ common to all the primes, with

~~~math
              s\le d\ll n g^{5/4}(\ln(1/g))^{-3/4},                   \tag{2}
~~~

where $d$ is the degree of the unit constructed below. The two cases give more.

* If $q\nmid s$, the same conclusion holds with **$`B_I`$ in place of $`R_I(q)`$**, giving $`\ln|Y_I|\ge(\ln2-Ce^{-v})|I|`$. The estimate with $`B_I`$ also holds for all composite $q$ in the range coprime to $d$.
* If $q\mid s$, (1) with $v=T$ holds on **every** mask in the whole word, without sampling or restricting the number of rows.

In particular at $k=1$ and fixed $D,v$, at most a bounded number of steps fail the mixed estimate at any prime in the range. If $d\ln n\le n/64$, one may increase $T$ to $\max(T,n/(64d))$. Whenever $e^v>\sqrt n$, the conclusions about $`R_I(q)`$ or $`B_I`$ are exact equality to one on the indicated masks.

## One lift and the two cases

Apply the [simultaneous lattice lift (1)–(5)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md). At penalty $\ln\sqrt2$ its normalized cost $t$ lies between $g/2$ and $48g$. The nontorsion algebraic unit $\alpha$ reducing to $x$ has log measure $H\le t$, degree $d$ satisfying (2), and monic minimal polynomial $F$. Put $s$ equal to the gcd of the positive exponents in the support of $F$. For every mask $I$ and $0\le v\le T$, the minimum

~~~math
   \min_{L\subseteq \Lambda_I(z)}
          \{(|I|-\mathop{\mathrm{rank}}L)v+\ln\det L\},\qquad
   \Lambda_I(z)=\{u\in\mathbb Z^I:\sum_i u_i z^i=0\}
~~~

and its minimizing lattices agree at $z=x$ and $z=\alpha$. Here $\det L$ is covolume in the span, $\det 0=1$. This follows since $\ln(1/t)/(256t)\ge T$ for sufficiently small absolute $`c,g_0`$, and the quoted lift gives the stated enlargement as well.

Write $K=\mathbb Q(\alpha^q)$ and $E=[\mathbb Q(\alpha):K]$. Every conjugate of $\alpha^q$ has $E$ preimages among the conjugates of $\alpha$, so $b=\ln M(\alpha^q)=qH/E$. At a prime $q$ the case $E=q$ is equivalent to $q\mid s$. Indeed in that case the polynomial of $\alpha^q$ composed with $X^q$ has degree $d$ and equals $F$. Conversely if $F$ is a polynomial in $X^q$, each fiber contains all $q$ rotations.

Suppose first that $q\nmid s$ is prime or that $(q,d)=1$. Then $(q,E)=1$. Choose integers $j,l$ with $jE+lq=1$. The unit $`\beta=(N_{\mathbb Q(\alpha)/K}\alpha)^j(\alpha^q)^l`$ generates $K$ since $\beta^q=\alpha^q$. Hence $b=q\ln M(\beta)$. Using the [degree bound (1)](the-next-term-in-the-prime-cycle-growth-bound.md#the-bound-at-every-prime) and the positive minimum in bounded degree gives, uniformly,

~~~math
       q\ge b\gg q(\ln\ln n/\ln n)^3\ge q^{1/4}
~~~

for all sufficiently large $n$, with the last comparison using the lower cutoff on $q$.

Use the [bounded-exceptions theorem (1)](a-bounded-number-of-exceptions-at-polynomial-powered-measure.md#the-probability-with-exponent-minus-one) at $\delta=1/8,\rho=1$ with $V=(1+D)^k v$. Its size parameter $3+D+V$ raised to its fixed power is at most $q^{1/8}$ after taking $`\gamma_k`$ small enough. The resulting exceptional probability is at most $`(2+D+v)^{C_k}/q`$. A coincidence of residues gives a witness of measure zero. By [the deterministic reduction (3)](near-full-entropy-on-a-fixed-number-of-random-residue-classes.md#from-a-relation-lattice-to-one-polynomial), any positive-rank relation lattice for $\alpha$ of log covolume below $v$ times its rank on any of our masks gives a witness of measure at most $V$. Outside the exceptional set neither is possible. Therefore the zero lattice attains the minimum at $\alpha$ and hence at $x$.

Now suppose $q\mid s$ is prime. Take a largest-rank minimizing lattice of the modular kernel at $T$ and write $W$ for its real span. It is also minimizing at $\alpha$. Each vector of that lattice vanishes separately in every row at $\alpha$, because $1,\alpha,\ldots,\alpha^{q-1}$ are linearly independent over $K$. The same holds for every integral vector in $W$, by taking rational linear combinations before reducing the zero row readings modulo $p$.

## Counting after orthogonal projection

In the first case use $W=0$ and the given $v$. In the second case use the span just constructed and $v=T$. Project the modular kernel orthogonally off $W$ to obtain a lattice $\Gamma$. For every sublattice of $\Gamma$ of rank $j$ the determinant is at least $e^{vj}$. Otherwise lifting its basis and adjoining the minimizing lattice would lower the cost.

In the first case take all binary words giving one sum. In the second take one binary representative for each tuple of row values giving one sum. Subtract one fixed representative and project. All images are in $\Gamma$ with norm at most $`\sqrt{|I|}`$. They are distinct by the choice of $W$, since in the second case a difference killed by projection cannot change even one row value. If $`e^v>\sqrt{|I|}`$ the rank-one estimate leaves only zero. In general $e^{-v}\Gamma$ has all subdeterminants at least one. Applying the [Gaussian bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) with weight $`\exp(-e^{-v}\|y\|^2)`$ on $\Gamma$ bounds the log count per bit by

~~~math
             e^{-v}-\ln(1-\exp(-c_1 e^v))\le C e^{-v}.
~~~

This proves both cases. In the second case, injectivity of the sampled residue map, when requested, fails with probability at most $(1+D)^{2k}/q$ by the union bound on nonzero differences, since $`D<q`$ and $q$ is prime.

## Average loss and exact sums

For $`D\le q^{\gamma_k}/2`$ let $L(a)$ be the largest $`\ln R_I(q)/|I|`$ on the allowed masks and translates. When $q\nmid s$ is prime, or $(q,d)=1$, one may use $`\ln B_I/|I|`$ instead. Then

~~~math
         \mathbb E L(a)\ll_k \frac{(1+D)^{C_k}}{q}+e^{-T}.             \tag{3}
~~~

Indeed $L(a)\le\ln2$. Sum the probabilities of exceeding $Ce^{-j}$ with weights $O(e^{-j})$ for integers $`1\le j\le\min(T,q^{\gamma_k}/2)`$. The sum of $`(2+D+j)^{C_k}e^{-j}`$ is $`O_k((1+D)^{C_k})`$, and the endpoint term is $`O_k(e^{-T}+1/q)`$.

For example, suppose $`g\le c_2(\ln\ln n)^{3/5}/(\ln n)^{4/5}`$ for a sufficiently small absolute $`c_2`$. Equation (2) gives $d\ln n\le n/64$, so we can take $v=\ln n$. For each fixed $`0<\epsilon<1`$ there are $\eta>0$ and $A$ depending only on $k,\epsilon$ such that for $(\ln n)^A\le q\le n$ prime, $D=\lfloor q^\eta\rfloor$, the probability of any mixed collision is at most $q^{-1+\epsilon}$. Choose $\eta$ small and then $A$ large so that $`D+v\le q^{\gamma_k}`$ and $`(2+D+v)^{C_k}\le q^\epsilon`$. For $q\nmid s$ this rules out all binary collisions on the sampled rows, even before erasures. The result does not control a positive fraction of all $q$ rows at once in this case.
