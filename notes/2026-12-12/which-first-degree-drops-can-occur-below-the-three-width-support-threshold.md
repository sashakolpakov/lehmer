# Which first degree drops can occur below the three-width support threshold?

For a nontorsion algebraic unit $\alpha$, let $S_j(\alpha)$ be the set of binary sums of its first $j$ powers starting with $1$, and put $s(\alpha)=\lim_{j\to\infty}j^{-1}\ln|S_j(\alpha)|$. Write $a=(\ln2)/6$. A unit with $s(\alpha)<a$ would give failures of the three-width prime product by reduction. Suppose such a unit exists and choose one of least degree. Write $K=\mathbb Q(\alpha)$.

Every odd prime power generates the full field, in the sense that $\mathbb Q(\alpha^{\ell^k})=K$ for each odd prime $\ell$ and $k\ge1$. More generally call $m$ a first drop if $\mathbb Q(\alpha^m)\ne K$ and all its proper positive divisors preserve the field. Let $q$ be the least prime divisor of $m$. At every first drop there are the following restrictions.

* The relative field $K/\mathbb Q(\alpha^m)$ is cyclic of degree exactly $q$, and $K$ contains a primitive $`m`$th root of unity.
* When $q$ is odd, $m=qh$ with $h>1$, $q\nmid h$, and every prime dividing $h$ is $1\bmod q$. When $q=2$, $m>2$ and the relative involution inverts every $`m`$th root of unity.

Thus all odd exponents whose distinct prime divisors have no pair $q<\ell$ with $q\mid(\ell-1)$ preserve the field. For instance the powers at $9,15,25,35$ all preserve it. These restrictions are necessary. They leave open the existence of a unit below the stated support threshold. [Connection to the finite prime product](a-triangular-product-of-ordinary-subset-counts-at-the-same-prime.md#what-a-fixed-number-of-factors-would-establish)

## Two consequences of choosing least degree

Write $H=\ln M(\alpha)$, where $M$ is Mahler measure. The native atom inequality gives $s(\alpha)\ge I(H)$ for the increasing function $I$ defined by $v=\sqrt{1-e^{-2H}}$ and $`I(H)=v\,\mathrm{arctanh}(v)-H`$. At $H=2a$ its positive series gives $I(2a)\ge(1-2^{-2/3})/2>a$. Therefore $H<2a$. For any unit $\gamma$, the elementary embedding-lattice upper bound gives $s(\gamma)\le\ln M(\gamma)$. Indeed its binary sums at each embedding have size at most $j\max(1,|\gamma_i|^{j-1})$. Counting points of the fixed lattice of its order inside this box gives at most a degree-dependent polynomial in $j$ times $M(\gamma)^j$. [Native atom bound and its series](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

Every root-of-unity multiple $\xi\alpha$ with $\xi\in K$ generates $K$. Otherwise its degree would be at most half the degree of $K$, and its log measure at most $H/2<a$. This follows because a torsion twist preserves absolute logarithmic height and log measure is degree times that height. Its support rate would be below $a$ at a smaller degree.

Also a full drop $[K:\mathbb Q(\alpha^\ell)]=\ell$ at a prime $\ell$ is impossible. In that case $1,\alpha,\ldots,\alpha^{\ell-1}$ are linearly independent over $\mathbb Q(\alpha^\ell)$. Grouping binary positions by residue modulo $\ell$ gives $|S_{\ell j}(\alpha)|=|S_j(\alpha^\ell)|^\ell$. The two units have the same limiting support rate, and $\alpha^\ell$ has smaller degree.

## The action on the conjugates

Fix a first drop $m$ and put $E=\mathbb Q(\alpha^m)$, $L=K(\mu_m)$. The extension $L/E$ is Galois as the splitting field of $T^m-\alpha^m$. On its roots $\alpha\zeta^i$, where $\zeta$ is primitive of order $m$, automorphisms act as $i\mapsto u i+b$ on $\mathbb Z/m$. This action is faithful. If its group contained a nonidentity translation, some power would be a translation of prime order $\ell$. Then all $\ell$ roots $\alpha\mu_\ell$ would be conjugate over $\mathbb Q(\alpha^\ell)$, giving the excluded full degree drop. Projection of the group to the slopes is therefore injective, so the group is abelian.

An element moving $\alpha$ must give a ratio $\sigma(\alpha)/\alpha$ of exact order $m$. A ratio of proper order $d\mid m$ would already give a degree drop at $d$. An automorphism fixing $\alpha$ commutes with $\sigma$, so fixes this primitive ratio as well and is the identity on $L$. Consequently $L=K$, and $G=\mathrm{Gal}(K/E)$ acts freely on the conjugates of $\alpha$. [Affine action and the translation argument](../../solved-conjectures/research/lehmer-mahler-measure/when-several-prime-powers-of-a-small-binary-support-fail-to-expand.md#which-phases-survive-reduction)

For every nonidentity element, the displacement $b$ is coprime to $m$. In the induced action on $\mathbb Z/q$, the stabilizer of zero is trivial. Its orbit therefore has size $g=|G|\le q$. If $g<q$ then $(g,m)=1$. The norm $N_{K/E}(\alpha)$ is $\alpha^g\eta$ for some $\eta\in\mu_m$. Take integers $b,c$ with $bg+cm=1$. The element $N_{K/E}(\alpha)^b(\alpha^m)^c=\alpha\eta^b$ lies in the proper subfield $E$, contradicting the result about twists. Hence $g=q$. This also excludes a first drop at $m=q$, which would have been a full prime drop.

Take a generator $\sigma$ of $G$ and now use $\xi=\sigma(\alpha)/\alpha$ as primitive $`m`$th root. Write $\sigma(\xi)=\xi^u$. From $\sigma^q(\alpha)=\alpha$ we obtain

```math
                 1+u+\cdots+u^{q-1}\equiv0\pmod m .
```

For $q=2$ this says $u\equiv-1\pmod m$. For odd $q$, $u^q\equiv1\pmod q$ forces $u\equiv1\pmod q$. Write $u=1+qz$. Reducing the displayed sum modulo $q^2$ gives $q$, since $q$ is odd. Thus $q^2\nmid m$. At each other prime $\ell\mid m$, the image of $u$ cannot be one, since the sum would then be $q\not\equiv0\pmod\ell$. Its multiplicative order modulo $\ell$ is exactly $q$, proving $q\mid(\ell-1)$. These conditions apply at every divisibility-minimal drop, which proves the claims for other powers.

In particular, at a least-degree violating unit with a real embedding there are no drops at any power. A first drop would put $\mu_m$ in a field with a real embedding, forcing $m\le2$, and both choices preserve the field. This includes potential real Salem units, for which the original rate threshold remains undecided.
