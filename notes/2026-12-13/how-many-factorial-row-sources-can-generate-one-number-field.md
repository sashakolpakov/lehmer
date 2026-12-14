# How many factorial-row sources can generate one number field?

At the fixed threshold $s=10^{-6}$, every source field in the factorial polynomial count has abelian rational automorphism group. If the field has a real embedding, its rational automorphism group has order exactly two. In such a field at most **two distinct source polynomials** occur in any half-open interval $[u,2u)$ of positive logarithmic Mahler measures. These restrictions hold simultaneously over all field isomorphism classes.

Here the source of a degree-$`m!`$ polynomial is the polynomial $G$ obtained by removing the gcd of its support exponents. For $m\ge4096$, the factorial count injects into the polynomials $G$ with the following properties. The polynomial $G$ is the monic minimal polynomial of a nontorsion algebraic unit $\alpha$, its positive support exponents have gcd one, and $G(T^r)$ is irreducible over $\mathbb Q$ for every $r\ge1$. Its native degree $d$ satisfies $d\le m$. The number of binary sums on $L$ consecutive powers has limiting logarithm per site strictly below $s\ln(3/2)$, with natural logarithms throughout. The source field is $K=\mathbb Q(\alpha)$, of degree $d$. Every source passing this strict rate test occurs eventually. [Factorial-row count and normalization](the-polynomial-count-at-factorial-degrees-is-nondecreasing-from-4096.md)

## The measure and degree cutoffs

Put $`H=d\,h(\alpha)=\ln M(G)`$, where $h$ is absolute logarithmic Weil height. The real relation-space entropy bound gives a lower bound $J(H)=\ln2-\ln(1+\exp[-(e^{2H}-1)/2])$ for the natural logarithmic binary support rate. Inverting the strictly increasing function gives

```math
 H\lt B_s=\tfrac12\ln\!\left(1-2\ln\!\left(2(3/2)^{-s}-1\right)\right),\qquad 0\lt s\le1.
```

In particular $B_s\le B_1=\tfrac12\ln(1+2\ln3)<1$. At $x=10^{-6}$, write $v=(e^{2x}-1)/2\ge x$. The increasing function $v/2-\ln\cosh(v/2)$ equals $J(x)$ at this $v$. Since $\ln\cosh(t)\le t^2/2$, we get $J(x)\ge x/2-x^2/8>x\ln(3/2)$. Hence $B_x<x$. [Binary entropy bound, equation (2)](decoding-a-binary-power-cube-from-its-real-relation-space.md#reading-one-sign-from-a-suffix)

At $s=10^{-6}$ this forces $d>10^{120}$. At $2\le d\le15$ Voutier gives $H>2/(\ln45)^3$. At $16\le d\le10^{120}$ his main theorem gives $H>\tfrac14(\ln\ln d/\ln d)^3\ge\tfrac14(5.6/277)^3>2\cdot10^{-6}$. The ratio decreases for $d\ge16$. Rational units have finite order. [Voutier, theorem and Corollary 2](https://arxiv.org/pdf/1211.3110#page=3)

## The generators occupy one line of the unit lattice

Fix a representative field $K$ of degree $d$. Each polynomial with source field isomorphic to $K$ has a root generating $K$. For two such roots $a,b$ satisfying $\ln M\le B\le1$, one has $h(a),h(b)\le B/d$. If the roots were multiplicatively independent modulo torsion, Pontreau's estimate would give

```math
 \sqrt{h(a)h(b)}\ \ge\ \frac{2\cdot10^{-21}}{\sqrt d\,(\ln(3d))^{13}}.
```

For $d\ge10^{120}$ this exceeds $1/d$. At the lower endpoint use $\ln(3d)<280$ and $2\cdot10^{39}>280^{13}$. The ratio $\sqrt d/(\ln(3d))^{13}$ is increasing above this endpoint. Thus all the roots in $K$ that generate $K$ at this ceiling occupy one rational line in the unit group modulo torsion. Its intersection with the unit lattice is infinite cyclic. For a generator $\eta$ of this intersection every such root is $a=\zeta\eta^n$, with $\zeta\in\mu(K)$ and $`n\in\mathbb Z\setminus\{0\}`$. [Pontreau, Corollaire I.1](https://www.impan.pl/shop/en/publication/transaction/download/product/82160#page=3)

The rational automorphisms of $K$ preserve that line and act on its lattice by a sign. Their joint action on the line and on $\mu(K)$ gives an injection

```math
 \mathop{\mathrm{Aut}}_{\mathbb Q}(K)\ \longrightarrow\ \{\pm1\}\times\mathop{\mathrm{Aut}}(\mu(K)).
```

Indeed, an automorphism in the kernel sends a source $a$ to $\xi a$ for some $\xi\in\mu(K)$ and fixes $\xi$. Its powers yield the orbit $a\langle\xi\rangle$. Applying every rational embedding shows that the whole root set of $G$ is invariant under $\langle\xi\rangle$, since embeddings permute the roots of unity of any specified order. If $t$ is the order of $\xi$, then $G(\xi T)$ is a scalar multiple of $G(T)$ and comparison of nonzero constant coefficients makes the scalar one. Hence $t$ divides every support exponent, forcing $\xi=1$. Fixing $a$ fixes $K$. Both target groups are abelian. This excludes every field with nonabelian automorphism group at $s=10^{-6}$, including nonnormal fields of arbitrarily large degree.

## Counting the possible generators

A real embedding forces $`\mu(K)=\{\pm1\}`$. If an odd prime $q$ divides $n$, either sign of $\eta^n$ is a $`q`$th power in $K$. For even $n$ the positive sign is a square in $K$. Each possibility violates irreducibility of $G(T^q)$ for the corresponding prime, by the tower degree of a root of $T^q-a$. Consequently $|n|=2^k$, and at $k\ge1$ only $a=-\eta^{\pm2^k}$ is possible. The measure is $`d\,2^k h(\eta)`$, so $[u,2u)$ selects at most one $k$. There are at most four candidate generators at $k=0$ and two at $k\ge1$. Below the logarithm of the plastic number, Smyth's theorem gives reciprocity. Taking the inverse pairs these candidates and leaves at most two polynomials at $k=0$, or one at $k\ge1$. The inverse conjugacy induces a nonidentity automorphism, giving order exactly two by the injection. Over all $H\le B\le1$ this yields $O(1+\ln\ln(3d))$ polynomials per field: Voutier gives $`d\,h(\eta)\gg(\ln(3d))^{-3}`$, even if $\eta$ has smaller degree, so only that many powers of two fit. The estimates here apply to $d\ge10^{120}$, as guaranteed at the stated small threshold. [Smyth's nonreciprocal bound, equation (15)](https://www.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=7)

For arbitrary signature put $w=|\mu(K)|$. Applying the relative height theorem to $\eta$ over $\mathbb Q(\mu(K))$ gives $`d\,h(\eta)\gg\varphi(w)/(\ln(2d))^{13}`$, since the relative degree is at most $d/\varphi(w)$. Thus at most $O(B(\ln(2d))^{13}w/\varphi(w))$ generators can occur, counting all $w$ twists and both signs of the exponent. Nonemptiness gives $\varphi(w)\ll B(\ln(2d))^{13}$, so $w\le2\varphi(w)^2$ gives $\ln w=O(1+\ln\ln(3d))$. The elementary bound $w/\varphi(w)\le1+\log_2w$ follows by ordering its distinct prime factors $p_i\ge i+1$. This gives $O((\ln(2d))^{13}(1+\ln\ln(3d)))$ polynomials per field at $B\le1$. The factorial count still ranges over all source fields satisfying these restrictions. [Amoroso and Zannier, Theorem 1.1](https://www.numdam.org/item/ASNSP_2000_4_29_3_711_0/)
