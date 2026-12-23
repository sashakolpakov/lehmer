# Binary doubling before the fifth logarithmic power

Let $\theta$ be a nontorsion algebraic unit of degree $d$ with minimal polynomial $P$ and log Mahler measure $H$. Write $`A_N=\sum_{i=0}^{N-1}\{0,\theta^i\}`$. Put $L=\ln d$ and $\ell=\ln L$.

**Lemma.** As $d\to\infty$ with $HL\to0$, uniformly for every integer $N\ge dL^{4.7}$,

~~~math
           \boxed{\displaystyle
           \ln\frac{|A_N+A_N|}{|A_N|}=(\ln2+o(1))d .}
~~~

**Proof.** Use the [stable recurrence construction](a-stable-recurrence-with-few-extra-roots.md#finding-a-stable-pair-of-widths) with $M=\lceil dL^{4.3}\rceil$, keeping $\lambda=\ell^{-10}$, $X=dL$ and $\sigma=\max(1,\sqrt{HL\ell})$. Here $X$ denotes the quantity called $D$ there. We check the changes.

* Now $X/M\le L^{-3.3}=o((\ell/L)^3)$. The initial codimension is still $o(M)$. At the selected $`M\le m<2M`$, comparison (5) there gives $Q=PA$ of degree $`D=d+a\ll X/\lambda<dL^2`$ and $\ln M(Q)-H\ll X/m$. Thus both end coefficients are units and the same [degree bound (3)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md) excludes nontorsion factors of $A$.
* In the [extra degree estimate](a-stable-recurrence-with-few-extra-roots.md#bounding-the-extra-degree), for $a>0$ we have $\ln(m/a)\ge2.3\ell$. With $g=m-D$, $b=\lfloor g\sigma/L\rfloor$ and $v=g-b$, this still gives $\ln(b/a)\ge\ln(m/a)-\ell-O(1)\ge\frac12\ln(m/a)$. For the same primes $q\asymp L\ell/\sigma$ we have $2qv\le dL^{10}$, $\ln(2qv/a)\asymp\ln(m/a)$ and $X/m=o(H)$. The final concavity error $X(a+b)/m$ is $O(d\sigma)$ since $`a<dL^2`$ and $b\le m\sigma/L$. Hence $a\ll d\sigma/\ell=o(d)$.

The [dual and increment bounds (2)](a-stable-recurrence-with-few-extra-roots.md#the-dual-and-the-endpoint-projections) follow from optimality as before. Take $n=\lceil dL^{4.7}\rceil$ and $l=\ln\ln D$. Then $n/m\gg L^{0.4}>l^7$, $n\le D(\ln D)^{20}$ and $\lambda\le2l^{-10}$ eventually. By the [extension theorem](rounding-all-prefixes-into-one-entropy-estimate.md#the-extension-theorem), for $N\ge n$ the binary readings $`B_N`$ modulo $Q$ and their centered zonotope $`Z_N`$ satisfy

~~~math
        \ln|jB_N|=\ln\mathop{\mathrm{vol}}(Z_N)+D\ln j+o(d)
                  \qquad(j=1,2).
~~~

For reduction $\pi$ modulo $P$, put $`r_j=|2jZ_N\cap\ker\pi\cap\mathbb Z^D|`$. The [kernel comparison (7)](the-doubling-cost-at-all-later-widths-and-alphabets.md#the-kernel-at-the-current-scale) gives the same formula for $`\ln(r_j|jA_N|)`$ since $a=o(d)$ and $D^2/N=o(d)$. As $`1\le r_2/r_1\le9^a`$, subtraction proves the lemma.
