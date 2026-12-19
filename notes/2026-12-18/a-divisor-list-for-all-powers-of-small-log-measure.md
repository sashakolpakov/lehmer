# A divisor list for all powers of small log measure

Write $H(\alpha)$ for the log Mahler measure of a nontorsion algebraic unit, $d$ for its degree, and $H_d$ for the least positive such log measure up to degree $d$. Let $m$ be the gcd of the positive exponents in the minimal polynomial of $\alpha$. Use the squarefree radical $`\mathop{\mathrm{rad}}(t)`$ and Euler's function $\varphi$, both taking value one at $t=1$. Define a finite set for $T\ge0$ by

~~~math
        \mathcal D(T)=\{tu:\ 1\le t\le T,\quad
                              u\mid 2\varphi(\mathop{\mathrm{rad}}(t))\},
~~~

with positive integers $t,u$.

**Theorem.** Simultaneously for all positive integers $q$,

~~~math
  \boxed{\displaystyle
       H(\alpha^q)\le T H_d
                 \quad\Longrightarrow\quad
            \frac{q}{\gcd(q,m)}\in\mathcal D(T).}                       \tag{1}
~~~

In particular

~~~math
 \begin{aligned}
    H(\alpha^q)&\ge H_d\sqrt{\frac{q}{2\gcd(q,m)}},
    \\ \#\{q\ge1:H(\alpha^q)\le T H_d\}
            &\le\tau(m)|\mathcal D(T)|\le\tau(m)T^{1+o(1)}
                                      \qquad(T\to\infty).
 \end{aligned}                                                         \tag{2}
~~~

Here $\tau$ counts positive divisors and the error is uniform in the unit. When $m=1$ and $H(\alpha)=H_d$, every $1\le q\le T$ already qualifies. The power of $T$ in the count is therefore sharp in this class. A least-degree minimizer at each degree cutoff belongs to the class, since removing a common exponent factor preserves measure.

The proof uses the action on roots of unity. Splitting the prime factors of a stride into two sets lets us charge the degree loss to one set and take a norm using only the other.

## Exact factorization of a stride

Put $h=\gcd(q,m)$, $\gamma=\alpha^h$, $s=q/h$, $K=\mathbb Q(\gamma)$, $E=\mathbb Q(\gamma^s)$, $e=[K:E]$. Then $\deg\gamma=d/h$, $H(\gamma)=H(\alpha)$, and $s$ is coprime to the exponent gcd $m/h$ of the minimal polynomial of $\gamma$. Indeed write the original irreducible polynomial as $R(X^h)$. The polynomial $R$ is irreducible and the log measure is unchanged.

There are positive integers $t,u$ and a nontorsion unit $\beta\in E$ such that, with $f=[E:\mathbb Q(\beta)]$,

~~~math
 \boxed{\displaystyle
   s=tu,\qquad u\mid e,\qquad u\mid 2\varphi(\mathop{\mathrm{rad}}(t)),
        \qquad H(\alpha^q)=tfH(\beta),\qquad
        H(\beta)=\frac{u}{ef} H(\alpha).}                              \tag{3}
~~~

The factor two in the divisibility can be omitted when $4\nmid s$. The degree of $\beta$ is $d/(hef)$.

Use the [cyclotomic containment (1)](the-cyclotomic-field-between-a-unit-and-its-powers.md#proof-of-the-containment) to write

~~~math
     E\subseteq K\subseteq E(\mu_D),\qquad
       D=\begin{cases}
              \mathop{\mathrm{rad}}(s)&4\nmid s,
              \\ 2\mathop{\mathrm{rad}}(s)&4\mid s .
          \end{cases}
~~~

Here $\mu_j$ denotes the group of $`j`$th roots of unity. For completeness, over $F=E(\mu_D)$ take the least $k\ge1$ with $\gamma^k\in F$. Then $k\mid s$ and $X^k-\gamma^k$ is irreducible over $F$ by the binomial criterion as in the linked proof. For each prime $\ell\mid k$, if $\gamma^k$ were an $`\ell`$th power in $F$ then $\gamma^{k/\ell}\in F$ since $\mu_\ell\subseteq F$. When $4\mid k$ the exceptional $-4$ times a fourth power is itself a fourth power since $i\in F$. Irreducibility over $\mathbb Q(\gamma^k)$ forces the minimal polynomial of $\gamma$ to be a polynomial in $X^k$, so $k=1$ by coprimality.

The extension $E(\mu_D)/E$ is abelian, hence $K/E$ is Galois and abelian. Write $G=\mathrm{Gal}(K/E)$. For $\sigma\in G$ set

~~~math
       c_\sigma=\sigma(\gamma)/\gamma\in K\cap\mu_s,\qquad
       c_{\sigma\tau}=c_\sigma\,\sigma(c_\tau).
~~~

Factor $s=AB$ into coprime integers. Put the full prime power $\ell^v\parallel s$ in $A$ when $\mu_\ell\subseteq E$, and in $B$ otherwise. The Galois group of $E(\mu_D)/E$ fixes $`\mu_{\mathop{\mathrm{rad}}(A)}`$ pointwise. Its order divides $`\varphi(\mathop{\mathrm{rad}}(B))`$ times a factor of two allowed only at $4\mid s$. This follows by restricting the cyclotomic action separately at each prime. Therefore

~~~math
                     e\mid 2\varphi(\mathop{\mathrm{rad}}(B)).            \tag{4}
~~~

### Removing the components supported on B

There exists $\xi\in K\cap\mu_B$ for which $\delta=\xi\gamma$ satisfies $\delta^A\in E$. Work separately at each prime $\ell\mid B$. If $\mu_\ell\not\subseteq K$, the $\ell$-components of all $c_\sigma$ are already trivial. Otherwise choose $\tau\in G$ acting nontrivially on $\mu_\ell$, possible because the fixed field is $E$. On the $\ell$-primary subgroup of $K\cap\mu_s$ the map $v\mapsto\tau(v)/v$ is bijective. Indeed it raises elements to a power prime to $\ell$. For $c_{\sigma,\ell}$ the $\ell$-component, choose $\xi_\ell$ in this subgroup with

~~~math
                      \tau(\xi_\ell)/\xi_\ell=c_{\tau,\ell}^{-1}.
~~~

After replacing $\gamma$ by $\xi_\ell\gamma$, the new $\ell$-component is trivial at $\tau$. Since $\sigma\tau=\tau\sigma$, each new component at $\sigma$ is fixed by $\tau$, hence is trivial by the same bijectivity. The corrections at different primes do not interfere. Their product supplies $\xi$.

### Taking the norm

Let $u=\gcd(e,A)$. Choose integers $b,c$ with $be+cA=u$, and set

~~~math
           \beta=N_{K/E}(\delta)^b(\delta^A)^c\in E,\qquad t=s/u .
~~~

This is a unit and $\beta/\gamma^u\in\mu_s$ because every conjugate of $\delta$ over $E$ differs from $\gamma$ by an $`s`$th root of unity. Thus $\beta$ is nontorsion. Its absolute logarithmic height is $u$ times that of $\gamma$. The degrees of $\beta,\gamma^s,\gamma$ are respectively $d/(hef),d/(he),d/h$. Multiplying absolute heights by these degrees gives (3), using $B\mid t$ and (4) for the divisibility. No assertion that $\beta$ generates $E$ is needed.

Since $H(\beta)\ge H_d$, (3) proves (1). Also $u\le2t$, proving the first line of (2). The count follows since $h\mid m$ and

~~~math
             |\mathcal D(T)|\le\sum_{1\le t\le T}
                       \tau(2\varphi(\mathop{\mathrm{rad}}(t)))
                      \le T^{1+o(1)}.
~~~

For the last bound, fix $\eta>0$. For every prime $r>2^{1/\eta}$ and integer $a\ge0$ we have $1+a\le r^{a\eta}$. The finitely many smaller primes contribute a bounded factor depending on $\eta$ by taking the supremum of $(1+a)r^{-a\eta}$ for each. Thus $\tau(v)\ll_\eta v^\eta$.

## When the original log measure is less than twice the minimum

Suppose $H(\alpha)<2H_d$. Then the integer $ef/u$ in (3) is strictly below two since $H(\beta)\ge H_d$. Thus $f=1$ and $e=u$. In particular, writing $e_q=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]$ and $t_q=q/e_q$, we have

~~~math
          t_q\in\mathbb Z_{\ge1},\qquad H(\alpha^q)=t_qH(\alpha),
          \qquad \frac{e_q}{\gcd(q,m)}
                              \mid 2\varphi(\mathop{\mathrm{rad}}(t_q)).  \tag{5}
~~~

Two consequences are useful for reading a binary word.

* $t_q=1$ exactly when $q\mid m$. Indeed equality $e_q=q$ forces the minimal polynomial of $\alpha$ to equal that of $\alpha^q$ evaluated at $X^q$, by degrees. Conversely a full substitution supplies all $q$ independent directions over $\mathbb Q(\alpha^q)$.
* If $q$ is a power of an odd prime and is coprime to $m$, then $t_q=q$. For (5) without the factor two gives $`e_q\mid\varphi(\mathop{\mathrm{rad}}(t_q))`$ and this last integer is prime to the base prime. For powers of two coprime to $m$ the only possible losses are $e_q=1,2$.

Under the same strict bound on $H(\alpha)$, each fixed $t_q=t$ can occur at most $`\tau(m)\tau(2\varphi(\mathop{\mathrm{rad}}(t)))`$ times. The only data used in this multiplicity bound are the common exponent factor and the integer value of the height ratio.

## Many degrees stay unchanged

Assume $m=1$ and $H(\alpha)<2H_d$. For every integer $M\ge1$,

~~~math
    \#\{q\le M:e_q=1\}\ge M/6,\qquad
              \sum_{q\le M}q/e_q\gg M^2.                              \tag{6}
~~~

There is also a comparison after imposing a common prime stride. For every sufficiently large real $K$ there is a prime $k$ with $cK\le k\le K$ such that simultaneously for every $M\ge1$

~~~math
       \#\{q\le M:e_{qk}>e_q\}\ll M/K.                       \tag{7}
~~~

No inequality between $K$ and $M$ is needed.

Take $N$ to be the lcm of all finite orders of quotients $\alpha'/\alpha$ with $\alpha'$ conjugate to $\alpha$. For any $j$ one has $\mathbb Q(\alpha^N)\subseteq\mathbb Q(\alpha^j)$ since every embedding fixing $\alpha^j$ fixes $\alpha^N$. The group $G=\mathrm{Gal}(\mathbb Q(\alpha)/\mathbb Q(\alpha^N))$ is abelian by the containment above, since $m=1$. Let $G_j$ be the subgroup fixing $\alpha^j$ for any $j\ge1$. It has order $e_j$. For each subgroup $V$ let $b$ be the lcm of the orders of $\sigma(\alpha)/\alpha$ over $\sigma\in V$. Then $V\subseteq G_b$ and $|V|\mid b$, since $e_b\mid b$ by (5).

For each odd prime $r\mid |G|$ there is a **unique** subgroup of order $r$. To see this, take all elements with $\sigma^r=1$ as $V$. For such an element write $z=\sigma(\alpha)/\alpha$ and $w$ for its $r$-primary component. If $w$ has order $r^j>1$, then $\sigma(w)=w^v$ for some $v\equiv1\bmod r$, since the action has order dividing $r$. Now

~~~math
           w^{1+v+\cdots+v^{r-1}}=1,\qquad
                1+v+\cdots+v^{r-1}\equiv r\bmod r^2 .
~~~

The identity follows by telescoping and the congruence by expanding at $v=1$ for odd $r$. Thus $j\le1$. By $|V|\mid b$ the group $V$ has at most $r$ elements, proving uniqueness by Cauchy's theorem.

For a generator $\sigma$ of this subgroup the order $b_r$ of $z$ equals the lcm for the subgroup since the other ratios are products of conjugates of $z$. Consequently $r\mid b_r$ and its $r$-part is exactly $r$. If $b_r=r$ the entire set of $r$ rotations of $\alpha$ occurs among its conjugates, since $\sigma$ fixes $\mu_r$. Then $e_r=r$, contradicting $m=1$. For any other prime $p_r\mid b_r$, the action of $\sigma$ on the $p_r$-primary part of $z$ has order $r$. A trivial action there would force that part to have $`r`$th power one by telescoping. Hence $r\mid p_r-1$ by the order of the group of automorphisms of a cyclic prime-power group. Fix one such $p_r$ for each $r$. We have shown

~~~math
                r\mid e_j\quad\Longrightarrow\quad r p_r\mid j,
                          \qquad p_r\ge r+1 .                         \tag{8}
~~~

Indeed $G_j$ then contains the unique subgroup of order $r$.

Among the odd $q\le M$, those with $e_q>1$ have an odd prime divisor of $e_q$ and hence number at most $M\sum_{r\ge3}1/(r(r+1))=M/3$, even summing over all integers $r\ge3$. This leaves at least $M/6$ indices. Summing the smallest possible such indices proves (6).

### One prime preserving almost every index

The group $G$ has at most three cyclic subgroups of each prime-power order $r^j$. For odd $r$ the Sylow subgroup is cyclic by uniqueness at order $r$ and the structure theorem for finite abelian groups. At two, in the Sylow subgroup take the subgroup fixing every fourth root of unity in $\mathbb Q(\alpha)$. Its index is at most two. For every involution in this subgroup the two-part $w$ of the ratio above has order at most two. Indeed if its order were at least four, then $v\equiv1\bmod4$ and $w^{1+v}=1$ would be impossible. Apply $|V|\mid b$ to the subgroup of elements of order dividing two in this subgroup. It has at most two elements, proving cyclicity of the subgroup fixing the fourth roots. Thus the Sylow subgroup is cyclic or the product of a cyclic group and a group of order two. In the latter case it has at most three subgroups of order two and at most two cyclic subgroups of any given larger order, by counting generators.

Take as candidates all primes $cK\le k\le K$, with fixed small $c>0$, so there are $\gg K/\ln K$ candidates. We use the elementary bounds $\pi(X)\asymp X/\ln X$. Indeed $\binom{2b}b\ge4^b/(2b+1)$ and each prime contributes at most $2b$ by the factorial valuation formula, giving the lower bound. For the upper bound, the product of primes in $(b,2b]$ divides $\binom{2b}b\le4^b$. Sum over powers of two to bound the sum of log primes through $X$ by $O(X)$ and separate the primes below $\sqrt X$.

If $k\mid e_{qk}/e_q$, (8) gives $p_k\mid q$ so there are at most $M/k$ such indices in $[1,M]$. Otherwise, if $e_{qk}>e_q$, choose a prime $r\mid e_{qk}/e_q$. We have $r<k$, since the splitting field of $X^k-\alpha^{qk}$ over $\mathbb Q(\alpha^{qk})$ has Galois group acting faithfully through affine maps of $\mathbb F_k$, and the degree $e_{qk}/e_q$ is the size of the orbit of $\alpha^q$ and divides $k(k-1)$. Some cyclic $r$-subgroup $V$ of order $r^j$ in $G_{qk}$ is not contained in $G_q$. Denote its lcm above by $b_V$. Then $r^j\mid b_V$, $b_V\mid qk$ and $b_V\nmid q$. In particular $k\mid b_V$ and $b_V/k\mid q$. The fraction of indices it can exclude is bounded by $k/b_V$, for every $M$.

We select a candidate by summing these bounds. Fix $\eta<c$ sufficiently small. For each $V$ of order $r^j<\eta K$ discard the unique candidate dividing $b_V$ if there is exactly one. There are at most $3\pi(\eta K)+O(\sqrt K\ln K)$ such discards by the subgroup count, so at least half the candidates remain. For each such small subgroup contributing to the remaining sum, at least two original candidates divide $b_V$, and all are distinct from $r$. Consequently

~~~math
           \sum_{k\mid b_V,\ k\ \mathrm{candidate}}\frac{k}{b_V}
                                  \ll\frac{1}{K r^j}.
~~~

Indeed with $l\ge2$ candidate divisors the sum is at most $l/(r^j(cK)^{l-1})$. Summing over small subgroups costs $O(\ln K/K)$.

For $r^j\ge\eta K$ the same sum restricted to $k\ne r$ is at most $1/r^j$, since the sum of distinct primes is at most their product for any nonempty list. Thus the total contribution is at most

~~~math
       3\sum_{r\le K,\ r\ \mathrm{prime}}
            \sum_{j\ge1:\ r^j\ge\eta K} r^{-j}
                 \le 6\pi(K)/(\eta K)\ll 1/\ln K .
~~~

Average over the remaining candidates. Some $k$ has total weight $O(1/K)$. Together with $M/k$ this proves (7) at every $M$ using one prime.
