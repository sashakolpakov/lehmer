# How many ordinary endpoints survive several multiplicative shifts?

For $S_m(u)=\{\sum_{j<m}b_ju^j:b_j\in\{0,1\}\}$, put $S_0=\{0\}$. At a prime let $n=\lfloor\log_2 p\rfloor$. The following counts use the unweighted set of the original binary endpoints.

Suppose $y$ is a reduction of a specified nontorsion algebraic unit $\alpha$ of degree $d$, with $H=\ln M(\alpha)\to0$ and $d\ln(2n)=o(nH)$. Every such reduction has the following profile. Take any finite nonempty list of integer shifts $r_i$ with span $s=\max r_i-\min r_i\le n$. Uniformly in both the shifts and their number,

$$
 \ln\left|\bigcap_i y^{r_i} S_n(y)\right|
     =(n-s)H+O\big(d\ln(2n)+nH^2\big).
$$

The same formula holds for the largest intersection after independently translating each set in the additive group. In particular, for $s/n\to\theta$ with $0<\theta<1$, the overlap is $|S_n(y)|^{1-\theta+o(1)}$. The interval of bits common to all the shifted words supplies the correct leading term for the largest possible overlap. Interior shifts can be imposed in any number.

There is a distinct threshold for the last individual surviving endpoint. For every positive $s$ with

$$
 n-1+d\ln(n)/H<s,\qquad d\ln(2n)+(n+s)H<\ln p,
$$

each additive translate of $y^s S_n(y)$ meets $S_n(y)$ in at most one point. Hence every pair in $S_n(y)+y^sS_n(y)$ gives a different sum. For the untranslated overlap the one common point is zero. At the other extreme $1,y,\dots,y^{n-1}$ already form a nonzero orbit segment inside $S_n(y)$ when the order is greater than $n$. Under the degree hypothesis above the longest nonzero orbit segment for the multiplier $y$ has $(1+o(1))n$ points. Indeed any consecutive run longer than the excluded separation supplies two forbidden nonzero points at that separation. One can choose that separation just beyond $n-1+d\ln n/H$ while satisfying the prime norm bound.

## The finite bounds giving the profile

Multiply the intersection by a common power so the smallest shift is zero. Its untranslated version contains $y^s S_{n-s}(y)$ for $s\le n$. Dividing by $y^{r_i}$ puts each of these endpoints inside the original $n$ sites. For the upper bound, just use the two extreme shifts with arbitrary additive offsets. If their intersection is nonempty, choose any one common point. Its two word representatives express the relative translation in the prime field as the reduction of a native value $c$. When $d\ln(2n)+(n+s)H<\ln p$ the remaining equalities all lift with the same $c$. Indeed subtract the two representations from those of the chosen point. A spurious equality would give a nonzero algebraic integer whose integral polynomial has coefficient one-norm at most $2n$ and degree below $n+s$; its absolute norm is less than $p$. The same inequality gives faithful reduction of ordinary endpoints at every width through $n$.

For distinct native points in a fiber of $A\cap(c+\alpha^s A)$, where $A=S_n(\alpha)$, write their difference as $\alpha^s b$, with $b\ne0$ a signed width-$n$ sum. At each embedding $\sigma$ both $b$ and $\alpha^s b$ have modulus at most $n\max(1,|\sigma\alpha|)^{n-1}$. Hence

$$
 |\sigma b|\le R_\sigma
       =n\max(1,|\sigma\alpha|)^{n-1-s},\qquad
 \prod_{\sigma} R_\sigma=n^d e^{(n-1-s)H}.
$$

The product includes both members of each complex pair. In particular if it is below one there cannot be two fiber points. For the cardinality bound divide all points by $\alpha^s$ and subtract one fixed point. The resulting algebraic integers lie in these coordinate boxes. When $s\le n$ each $R_\sigma$ is at least $n e^{-H}$, thus at least one for large $n$. Subdivide real and imaginary components into intervals of side $1/3$. At most one algebraic integer lies in any cell because the difference between two points in a cell has absolute norm strictly below one. Counting cells gives at most $(8n)^d e^{(n-1-s)H}$ points. This works for all translations.

The binary support at width $n-s$ has size at least $e^{(n-s)I(H)}$, with $I(H)=H-O(H^2)$ as $H\to0$. This is the lower bound for the common block. Together with the box count it proves the uniform profile, including the empty common block at $s=n$. The condition on $d\ln(2n)$ gives a relative $o(1)$ error after dividing the log by $nH$, and implies the prime norm test at every $s\le n+o(n)$. The fixed-source choice of sufficiently large split primes preserves this degree condition along a hypothetical sequence approaching Mahler measure one. [Native peak estimate](https://github.com/1337isnot1337/solved-conjectures/blob/9234c3d64588882fc69b77c79579e583a1ebf51a/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

This also bounds the average run, at the full width, more sharply than the maximum run. Write $N=|S_n(y)|$, $J(L)=|\bigcap_{j=0}^L y^j S_n(y)|$ and $b=|S_n(y)\setminus yS_n(y)|$. By a union bound on the first failed step, $N-J(L)\le Lb$. Put $E=(n-1)H+d\ln(8n)-\ln N$. Choosing $L=\lceil(E+\ln 2)/H\rceil$ makes $J(L)\le N/2$ by the preceding fiber estimate. In the specified degree regime, $E=O(d\ln(2n)+nH^2)=o(nH)$, so $1\le L\le n$ eventually. This gives

$$
  \frac bN\ \gg\ \frac{H}{1+d\ln(2n)+nH^2}.
$$

The nonzero orbits are runs, since a full periodic orbit inside the set would contradict the finite upper bound for the maximum length when $y$ has high order. For run lengths $l_i$, one has $J(L)-1=\sum_i(l_i-L)_+$ and $b$ is the number of runs. Thus their mean is $o(n)$ while the longest is asymptotic to $n$. For any real Salem source $1<\alpha<2$ the native lower bound can use $(n-s-1)H$ in place of $(n-s)I(H)$ when $s<n$. In fact sorted real binary sums through width $m\ge1$ have consecutive gaps at most one, by induction: the two copies overlap in their endpoint intervals or have gap at most one since $\alpha<2$. Their overall span is at least $\alpha^{m-1}$. Hence under the same faithful norm conditions the contribution $nH^2$ can be dropped from the displayed boundary denominator for Salem sources.

## Comparing the overlap directly to the observed support

The unknown entropy deficit $H-I(H)$ can be eliminated entirely if the reference scale is the original support itself. At any nontorsion algebraic unit let $Y_m=|S_m(\alpha)|$ and let $h=\lim_m m^{-1}\ln Y_m$, which exists by subadditivity. For $0\le s\le n$, every translated native overlap has size at most $(16n)^dY_{n-s}$, while the untranslated overlap through any set of shifts of span $s$ has size at least $Y_{n-s}$. This holds at every degree and positive width.

To prove the upper bound write a point of $S_n(\alpha)\cap(c+\alpha^s S_n(\alpha))$ as $u+\alpha^s v=c+\alpha^s v'$, with $u\in S_s$, $v\in S_{n-s}$ and $v'\in S_n$. Against a fixed feasible prefix $u_0$ the quotient $w=\alpha^{-s}(u-u_0)$ is an algebraic integer, since it is also the difference of two values $v'-v$. At an expanding embedding the first expression bounds its modulus by $s$. At each other embedding the second expression gives a bound of $2n$. Subdividing these boxes gives at most $(16n)^d$ possible prefixes, each allowing at most $Y_{n-s}$ middle blocks.

Similarly, a single value of $u+\alpha^m v$ with $u,v\in S_m$ comes from at most $(8m)^d$ pairs. Differences of the second components have modulus at most $m$ in each nonexpanding embedding, and their equality with $\alpha^{-m}$ times a difference of first components gives the same bound in the expanding embeddings. Consequently $Y_{2m}\ge Y_m^2/(8m)^d$. Iterating on $m,2m,4m,\ldots$ yields the uniform bounds

$$
 mh\le\ln Y_m\le mh+d\ln(16m)\qquad(m\ge1).
$$

Indeed the reciprocal powers of two in the telescoped error sum to one, and the additional terms from doubling the widths contribute exactly $d\ln 2$. It follows that the log of the untranslated intersection and of the largest translated intersection differs from $(1-s/n)\ln Y_n$ by $O(d\ln(2n))$. This gives a finite error relative to the observed support even when $h$ differs from $H$. The corresponding prime result holds whenever the two-word relative-translation test in the previous section is faithful.

## Eigenvalue counts at the edge of the restricted multiplication walk

Keep the nonzero ordinary endpoints as vertices. Give each direction $x\mapsto yx$ and $x\mapsto y^{-1}x$ weight $1/2$, killing any step that leaves this vertex set. This is a real symmetric matrix $P$ with Dirichlet boundary. It is different from the digit-addition transition matrix. In the degree regime of the profile, with $\operatorname{ord}_p(y)>2n$ for large $p$, its connected components are paths. Indeed its longest possible run has at most $(1+o(1))n$ vertices by the pointwise norm argument, so it cannot contain a whole multiplicative cycle. The original powers give a path of at least $n$ vertices. The longest path therefore has $l_{\max}\sim n$, and

$$
 1-\lambda_{\max}(P)\sim\frac{\pi^2}{2n^2}.
$$

The other eigenvalues near this edge count the occupied runs as well. On a path with $l$ vertices the sine eigenvectors give the eigenvalues $\cos(j\pi/(l+1))$, $1\le j\le l$. For integer $t\ge1$ let $N_t$ count the eigenvalues at least $\cos(\pi/(t+1))$, with multiplicity. Then

$$
 N_t=\sum_i\left\lfloor\frac{l_i+1}{t+1}\right\rfloor,\qquad
 \frac{J(t-1)-1}{l_{\max}}\le N_t\le J(t-1)-1.
$$

The inequalities follow on each path: for $l\ge t$ one has $1\le\lfloor(l+1)/(t+1)\rfloor\le l-t+1$. The run count subtracts the zero endpoint, which occurs in every shifted support and was removed from the matrix. For fixed $0<\theta<1$, take $t=\lfloor\theta n\rfloor$. Since $\ln n=o(nH)$, the overlap profile yields

$$
  \ln N_{\lfloor\theta n\rfloor}=(1-\theta+o(1))\ln|S_n(y)|.
$$

For fixed $0<\theta_1<\theta_2<1$ the difference of the two counts has the same leading logarithm as the first one, since the second-to-first ratio tends to zero. This counts eigenvalues in an explicit shrinking interval of width of order $n^{-2}$. The negative edge has the identical count by the bipartite symmetry of every path. The location of the top eigenvalue alone loses the ordinary support exponent. The number in each interval retains it. The conjectural lower bound would require that number to be exponential in $n$ with a fixed positive exponent rather than the conditional scale $nH$ obtained here.

There is an unconditional fixed-source consequence. For **every fixed nontorsion algebraic unit with $M(\alpha)<2$**, every sufficiently large prime at which it reduces to $y$ has the same directed one-step graph on $S_n(y)\setminus\{0\}$ as the algebraic graph. All tested pairs have width at most $n+1$ and any nonzero difference there has norm at most $(n+1)^d e^{nH}<p$. This transfers paths of all lengths, including runs whose individual shifts would not meet the direct prime norm bound. Natively the longest nonzero path has between $n$ and $n+O_\alpha(\ln n)$ vertices by the projective estimate. The number $N_{\lfloor\theta n\rfloor}$ consequently satisfies

$$
 \ln N_{\lfloor\theta n\rfloor}=(1-\theta)nh+O_\alpha(\ln n)
 \qquad(0<\theta<1\text{ fixed}).
$$

Here $h>0$ even without the peak bound: a conjugate has modulus greater than one, and at a fixed sufficiently large stride its powers have modulus at least two, giving independent binary digits by domination of the highest power. The preceding finite comparison therefore justifies subtracting the single zero endpoint in the count. For a real Salem source $1<\alpha<2$, the real gap bound and the conjugate box give $h=\ln\alpha$. In particular for Lehmer's degree-ten number $\tau$ the count at $t=\lfloor n/2\rfloor$ is $p^{(\ln\tau)/(2\ln2)+o(1)}$ at every sufficiently large reduction.

## The directed resolvent and the binary growth rate

At each fixed source just considered let $Q$ be the one-way multiplication shift restricted to the same nonzero vertices. On a path it is nilpotent. Consequently for $u>0$

$$
 F_p(u)=\frac{\langle\mathbf1,(I-uQ)^{-1}\mathbf1\rangle}{Y_n-1}
   =\sum_{j\ge0}u^j\frac{J(j)-1}{Y_n-1}
$$

is a polynomial even at and beyond $u=1$. A path of $l$ vertices contributes $\sum_{j=0}^{l-1}(l-j)u^j$ to its numerator. For each fixed $u>0$ and every sufficiently large reducing prime,

$$
 \ln F_p(u)=n(\ln u-h)_++O_{\alpha,u}(\ln(2n)).
$$

The lower bound comes from the constant term and the mandatory $n$-vertex path, using $Y_n\le e^{nh}(16n)^d$. For $j\le n$ the prefix estimate gives $(J(j)-1)/(Y_n-1)\le (C n)^{2d}e^{-jh}$ up to a constant at the fixed source. For $j>n$ the numerator is at most its polynomial bound at $j=n$ and all terms vanish by $j=n+O_\alpha(\ln n)$. Summing proves the upper bound. Thus the critical weight for positive exponential growth of this resolvent statistic is exactly $e^h$. For fixed Salem numbers below two it equals the Salem number. The statistic concerns a finite directed graph at each prime, so the limiting rate can be taken without assigning a value to a divergent integral.

## Survival for the binary affine walk on its own support

One can impose an entire prescribed binary input in the original affine walk. Choose $b_1,\ldots,b_L\in\{0,1\}$, $L\le n$, and follow $x_j=\alpha x_{j-1}+b_j$ starting from $x_0\in S_n(\alpha)$. The number of starting points for which *every* visited point remains in $S_n(\alpha)$ lies between $Y_{n-L}$ and $(16n)^dY_{n-L}$. Indeed all $x_0\in S_{n-L}$ work, because each update shifts their word and adds the prescribed bit. At the other extreme, the terminal condition alone puts $x_L$ in a translate of $\alpha^L S_n$ intersected with $S_n$, so the prefix bound applies. At a fixed unit with $M(\alpha)<2$ both labeled one-step graphs, with labels zero and one, transfer at every sufficiently large reducing prime by the same norm test with coefficient sum at most $2n+1$. Thus the estimate works for every fixed input word and its fair-bit average at those primes.

Suppose additionally that some conjugate is real and greater than one, and call it $R$. Remove the zero vertex and kill any exit from the remaining ordinary support. Write $P_*$ for the resulting matrix of the actual fair binary affine updates. Every nonzero native endpoint is at least one under this real embedding and strictly increases at each surviving step. Ordering vertices by their real value makes $P_*$ strictly triangular. Its spectrum consists entirely of zero, even after transfer to the prime graph. A surviving path of $L$ steps nevertheless satisfies only $R^L\le(R^n-1)/(R-1)$, allowing $L\le n+O_R(1)$, and $x_0=1$ survives every input through $n-1$ steps. The latter statement follows by placing one leading bit and the chosen subsequent bits in the same original $n$ sites.

For $u>0$ let $G_p(u)=\langle\mathbf1,(I-uP_*)^{-1}\mathbf1\rangle/(Y_n-1)$. Each coefficient is the probability of survival from a uniform nonzero ordinary endpoint, averaged over the fair bits. The preceding upper bound for each prescribed word is unaffected by deleting zero. For $L\le n$ it bounds the coefficient by $(C n)^{2d}e^{-Lh}$ up to a fixed-source constant, and the remaining $O_R(1)$ coefficients are no larger than the coefficient at $n$. The constant term and the surviving point $1$ at time $n-1$ supply the lower bound. Therefore

$$
 \ln G_p(u)=n(\ln u-h)_++O_{\alpha,u}(\ln(2n)).
$$

For every fixed Salem source below two the critical $u$ is its real Salem number. This calculation shows explicitly how the resolvent retains the binary support rate even when all the eigenvalues of this directed matrix are zero. The truncation here deletes all points outside the ordinary support as well as zero. It has a different state space from the single-deleted-state walk in the earlier scattering calculation. [Single-deleted-state boundary integral](https://github.com/1337isnot1337/solved-conjectures/pull/1314)

## One shrinking spectral interval at every high-order prime

There is a finite comparison for a band that excludes the top eigenvalue. It needs no algebraic source. For $1\le t\le n$ with $\operatorname{ord}_p(y)\ge 2(t+1)$, let $K_t$ count eigenvalues of the same killed symmetric walk in the half-open interval

$$
  \left[\cos\frac{\pi}{t+1},\ \cos\frac{\pi}{2(t+1)}\right).
$$

Then at each such prime and multiplier

$$
 \frac{|S_{n-t+1}(y)|-1}{4(t+1)}
       \le K_t\le |S_n(y)|-1 .
$$

The induced graph on nonzero endpoints comprises paths and possibly whole multiplication cycles. A path on $l$ points contributes $\lfloor(l+1)/(t+1)\rfloor-\lfloor(l+1)/(2(t+1))\rfloor$ eigenvalues to the band. It contributes $(l-t+1)_+$ length-$t$ consecutive windows. The eigenvalue count is at least the window count divided by $2(t+1)$, since the first floor is at least $(l-t+1)_+/(t+1)$ and subtracting the second leaves at least half the first. A full cycle of length $q=\operatorname{ord}_p(y)$ has eigenvalues $\cos(2\pi j/q)$ and contributes $2(\lfloor q/[2(t+1)]\rfloor-\lfloor q/[4(t+1)]\rfloor)$ band eigenvalues. This is at least $q/[4(t+1)]$ because $q/[2(t+1)]\ge1$. It has $q$ length-$t$ windows. Every nonzero endpoint in $y^{t-1} S_{n-t+1}(y)$ ends one such window, by shifting its binary word through the available sites. This proves the lower bound; the upper bound is the matrix dimension.

In particular take $t=\lfloor n/2\rfloor$. Two blocks of length at most $n-t+1$ cover all $n$ sites, so $|S_{n-t+1}|\ge|S_n|^{1/2}$. Thus an exponential lower bound for the number of eigenvalues in this *one band* is equivalent, up to absolute factors in the exponent, to exponential growth of the unchanged binary support over the same high-order marks and primes. The earlier unconditional independent-position lower bound already gives $K_t\ge 2^{c n(\ln\ln n/\ln n)^3}$ on a density-one set of primes, decreasing the absolute constant $c$ to absorb the window factor. The definition of the matrix uses $S_n$ itself. A proof of a uniform positive exponent would need independent information about the lengths of its occupied multiplication runs. [Ordinary independent-position bound](https://github.com/1337isnot1337/solved-conjectures/pull/1314)

## The mean boundary over observed widths

There is a purely finite criterion linking these boundaries to the original growth question. For any prime and multiplier let $Y_m=|S_m(y)|$, $r_m=Y_m/Y_{m-1}$ and $b_m=|yS_m(y)\setminus S_m(y)|$ for $m\ge1$. Then

$$
  (Y_{m+1}-Y_m)-(Y_m-Y_{m-1})\ \le\ b_m\ \le\ Y_m-Y_{m-1}.
$$

To see this use the shared block $U=yS_{m-1}(y)$ and put $V=yS_m(y)$. One has $U\subset V$, $S_m=U\cup(1+U)$ and $S_{m+1}=V\cup(1+V)$. At most $|V\setminus U|$ points outside $S_m$ come from $1+V$ and exactly $b_m$ come from $V$. The upper bound follows from $U\subset V\cap S_m$.

On an interval $a<m\le a+L$ write $h=L^{-1}\ln(Y_{a+L}/Y_a)$. Dividing the pointwise bounds by $Y_m$, summing and using Jensen's inequality gives

$$
  2(\cosh h-1)+\frac{r_{a+L+1}-r_{a+1}}{L}
   \ \le\ \frac1L\sum_{a<m\le a+L}\frac{b_m}{Y_m}
   \ \le\ 1-e^{-h}.
$$

Indeed the pointwise lower is $r_{m+1}-r_m+2(\cosh(\ln r_m)-1)$ and the pointwise upper is $1-e^{-\ln r_m}$. All ratios are in $[1,2]$. Taking the full interval $0<m\le n$ shows that a uniform positive lower bound for the average relative number of exits is equivalent to a uniform positive exponent for the ordinary binary support in the same prime and order ranges. The existence of one long run of powers does not settle this average.

The center of symmetry gives a lower bound at every individual algebraic width. Put $R=\max_\sigma|\sigma\alpha|>1$ and $S=S_m(\alpha)$. The reflections of $S$ and $\alpha S$ are respectively $x\mapsto s_m-x$ and $x\mapsto\alpha s_m-x$, where $s_m=1+\cdots+\alpha^{m-1}$. Their composition translates by $t=(\alpha-1)s_m=\alpha^m-1$. The triangle inequality for the cardinality of a symmetric difference gives $|(S+t)\setminus S|\le2|\alpha S\setminus S|$. If two points of an additive $t$-run in $S$ are $j$ steps apart, evaluation at a conjugate of modulus $R$ gives

$$
 j(R^m-1)\le j|\sigma(\alpha^m-1)|\le\sum_{i=0}^{m-1}R^i.
$$

Each such run has at most $1+\lfloor1/(R-1)\rfloor$ points. Counting one lost endpoint per run proves $|\alpha S\setminus S|/|S|\ge(1-1/R)/2$ at every $m$. For a Salem source this is $(1-e^{-H})/2$, uniformly in the degree and width. For a general unit the estimate may depend on how the expanding moduli share $H$. The scalar boundary itself transfers whenever the one-step graph transfers.

## Testing any scalar at the full original width

There is also a restriction applying to every high-order scalar $a$, including scalars unrelated in advance to $y$. On a density-one set of primes take any slow high-order mark, $|S_n(y)|=p^{o(1)}$, with the native unit from ordinary equality transfer. Write $E$ for either the ordinary support or its difference set $S_n(y)-S_n(y)$, and $E_0$ for its native counterpart.

After excluding a density-zero set of primes one can transfer the complete directed graph of nonzero incidences $x\mapsto ax$ *inside* $E$, simultaneously for every $a$. First ensure injectivity on the native points by excluding the nonzero norms of their pair differences. Choose representatives of the nonzero elements of $E_0$. Among all their ratios, no two native ratios can become equal at a reducing mark: for this, discard the prime divisors of each nonzero cross product $uv-wx$. With $|S_n(y)|\le e^{sn}$, the number of native quantities tested per label is $e^{O(sn)}$ and their log norms are $O(n\log(2n))$. The short-collision catalogue also costs $X^{O(s)+o(1)}$ on a dyad. Diagonalizing as $s\downarrow0$ gives one density-one prime set. A single nonzero incidence for $a$ now picks a unique native ratio $\beta$. Every other edge of the prime graph is present precisely when the corresponding native points have ratio $\beta$. [Ordinary transfer](which-short-ordinary-subset-sums-give-independent-power-lists-at-a-slow-prime.md#counting-nonnative-equalities-in-the-prime-field)

Write $h(\beta)$ for the absolute logarithmic Weil height. If a nonzero native point $b$ and $\beta^L b$ both belong to $E_0$, then

$$
 Ld\,h(\beta)\le V,\qquad V=d\ln n+(n-1)H.
$$

In fact the logarithm of the product over all places of $\max(|b|_v,|\beta^L b|_v)$, with the usual local-degree weights, equals $Ld\,h(\beta)$ by the product formula. Nonarchimedean terms are nonpositive since both points are algebraic integers. The archimedean contribution is at most $V$ by the coefficient box. If $a$ has order above $2d^2$ its lift cannot be torsion. Thus the graph of its action inside $E\setminus\{0\}$ consists of disjoint finite paths, each of length at most $1+\lfloor V/(d h(\beta))\rfloor$ in vertices. Each path contributes one lost endpoint to $|E\setminus aE|$. In the absence of any edge this lost count already equals $|E|-1$. Otherwise

$$
 |E\setminus aE|\ \ge\ \frac{|E|-1}{1+\lfloor V/(d h(\beta))\rfloor}.
$$

Dobrowolski's lower bound for a nontorsion algebraic integer extends here to all nonzero algebraic numbers: for a nonunit its absolute logarithmic Mahler measure is at least $\ln 2$. Since $\beta$ can have degree smaller than $d$, multiplying the usual bound by $d/[\mathbb Q(\beta):\mathbb Q]\ge1$ still gives $dh(\beta)\gg(\ln\ln(6d)/\ln(6d))^3$. Consequently the denominator above is $O(n(\ln(2n))^4/(\ln\ln(6n))^3)$ at every sufficiently slow mark, uniformly over every $a$ of order above $2n^2$. This permits the lost *fraction* to tend to zero. A positive lower bound on the ordinary exponential rate remains unresolved. [Explicit height bound](https://arxiv.org/abs/1211.3110)
