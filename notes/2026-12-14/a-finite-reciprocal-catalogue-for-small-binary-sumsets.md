# A finite reciprocal catalogue for small binary sumsets

Let $Y_n(\alpha)$ count the distinct sums of subsets of $1,\alpha,\ldots,\alpha^{n-1}$, including zero. Fix an integer $K\ge1$, put $r=\lfloor\sqrt K\rfloor$, $\ell=\lceil\log_2(2r)\rceil$ and $B=2^\ell$. **One list of short signed polynomials contains every reciprocal nontorsion unit source with $Y_n(\alpha)\le K$ at any width $n\ge4\ell$.** Here a source is the monic minimal polynomial of $\alpha$ over the rationals.

The construction factors at most $2(3^\ell-1)=O(K^{\log_4 3})$ nonzero inputs of degree below $4\ell$. An explicit multiplicity test leaves candidate factors of total degree at most $2r(6\ell-4)$. Testing ordinary subset sums at width $4\ell$ further reduces the total degree to $K^{O(1/\log\log K)}$ as $K\to\infty$. The first bound on the input count uses only reflection. The last bound uses a separate count of integer polynomials of bounded Mahler measure. At each requested width, the candidate factors can be tested by adjoining one binary position at a time and stopping at the first support larger than $K$.

## Two independent choices of reflected bits

Write $w=4\ell$, $i'=w-1-i$. On pairs indexed by $0\le i<\ell$ choose either $00$ or $11$. On the remaining pairs $\ell\le i<2\ell$ choose either $01$ or $10$. Subtracting a fixed offset, the two lists of steps are

~~~math
       \alpha^i+\alpha^{i'}\quad(0\le i<\ell),
       \qquad \alpha^i-\alpha^{i'}\quad(\ell\le i<2\ell).
~~~

Reciprocity gives a field involution $\sigma(\alpha)=\alpha^{-1}$. The rational-linear map $v\mapsto\alpha^{w-1}\sigma(v)$ squares to the identity. The two lists lie in its opposite eigenspaces, whose intersection is zero. If the two binary supports have sizes $U,V$, these choices of bits give exactly $UV$ ordinary endpoints. Hence $Y_n\le K$ forces $\min(U,V)\le r$. [Related trace estimates for reflected words](../../research/lehmer-mahler-measure/palindromic-binary-blocks-multiply-without-spacers-at-reciprocal-units.md)

For each list write a formal signed difference $W=\sum_i e_i(T^i\pm T^{i'})$, with each $`e_i\in\{-1,0,1\}`$. A nonzero sign vector makes a nonzero polynomial because its sites are disjoint. Give it weight $2^{\ell-h}$, where $h$ is the number of nonzero entries. This counts ordered pairs of binary words with precisely that difference.

For each monic irreducible reciprocal noncyclotomic factor $P$ of $W$, add this weight once to its score in the corresponding list. If that list has at most $r$ endpoints at $\alpha$, Cauchy–Schwarz gives at least $B^2/r$ ordered colliding pairs, including $B$ identical pairs. Thus some score for the minimal polynomial of $\alpha$ reaches

~~~math
                         T_K=\lceil B^2/r\rceil-B .
~~~

Keep the union of the factors reaching $T_K$ in either list. For the first list all signed differences are divisible by $T+1$, leaving degree at most $4\ell-2$. For the second, remove $T^\ell(T-1)$ to leave degree at most $2\ell-2$. The sum of weights on each list is $B^2-B$. Summing the scores times factor degrees and using $B\ge2r$ gives the promised bound

~~~math
     \sum_{P\ {\rm kept}}\deg P
        \le (6\ell-4)\frac{B^2-B}{T_K}
        \le 2r(6\ell-4).
~~~

The exact endpoint partition is preserved at the original finite prime width $a=\lfloor\log_2\lceil\log_2 p\rceil\rfloor$ for a colliding multiplier of order at least $\lceil\log_2 p\rceil$, at all sufficiently large primes. Thus the test applies to its reciprocal source whenever $a\ge4\ell$. If $\log K\le a/5$, it covers **all** sources at that width. Indeed Smyth's bound and the largest-atom estimate give $\log Y_a>a/5$ at every nonreciprocal nontorsion unit. [Signed-word transfer](the-exact-binary-count-at-all-but-one-prime-root-of-a-residue.md#lifting-a-collision-at-a-root) · [Nonreciprocal bound](testing-binary-growth-on-one-growing-prime-stride.md#the-full-test-and-its-endpoint)

## Filtering the list or splitting it into residue classes

Remove any candidate with $Y_w>K$. This leaves exactly the reciprocal sources with $Y_w\le K$, and it preserves every later failure. Each survivor has degree $d\le\log_2 K$, since its first $\min(d,w)$ powers are linearly independent and $K<2^{2\ell}$. It also has $M(P)<2$. Indeed the largest-atom estimate gives $\log Y_w/w\ge I(\log M)$, with $I(\log M)\ge(1-M^{-2})/2$ by integrating $`\mathop{\mathrm{arctanh}}(t)\ge t`$. At $M\ge2$ this gives at least $3/8$, whereas $\log K/w<(\log 2)/2$. The bounded-measure count through degree $D$ is $\exp(O(D/\log(2D)))$ at $M\le2$. Taking $D=\lfloor\log_2 K\rfloor$ and allowing up to $D$ roots per factor proves the stated total-degree estimate for the filtered list. [Largest-atom inequality](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Bounded-measure count](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

There is a smaller input list when the irreducible source has the form $P(T)=Q(T^h)$ for $h\ge2$. The polynomial $Q$ is irreducible and reciprocal. The powers $1,\alpha,\ldots,\alpha^{h-1}$ are independent over $\mathbb Q(\alpha^h)$ by the degree ratio. With $t=\lfloor n/h\rfloor$ and $J=\lfloor K^{1/h}\rfloor$, this gives $Y_t(\alpha^h)^h\le Y_n(\alpha)$, so each surviving $Q$ is in the catalogue for threshold $J$ whenever $t\ge4\lceil\log_2(2\lfloor\sqrt J\rfloor)\rceil$. This also handles repeated splitting by taking the full substitution exponent at once.

For $K\ge2$ and $n\ge6\log_2 K$ that width condition holds for every possible $h$. Indeed $2h\le\deg P\le\log_2 K$ and $4h\lceil\log_2(2\lfloor\sqrt J\rfloor)\rceil\le 2\log_2 K+8h$. Across **all** $h\ge2$ the number of signed-polynomial inputs is $O(K^{(\log_4 3)/2})$. The term $h=2$ gives this order and each of the $O(\log K)$ terms for $h\ge3$ is $O(K^{(\log_4 3)/3})$. Substitute $T^h$ in the retained factors and check irreducibility and the support. The case $h=1$ still requires the original search. These finite tests give no uniform positive lower bound for $\log Y_n/n$ as $n$ grows.

## An exact check at $K=4096$

Here $\ell=7$. The score test retains four polynomials of total degree 28. Each already exceeds 4096 ordinary endpoints at width 13, so every reciprocal nontorsion unit satisfies $Y_{28}>4096$. This is a lower bound for the minimum at width 28. The code counts each irreducible divisor of a signed word just once.

~~~gp
catalog(l,r)={
  my(C=Map(),B=2^l,cut=ceil(B^2/r)-B);
  for(f=0,1,
    my(scores=Map(),v);
    for(b=0,3^l-1,
      my(W=0,h=0);
      for(j=0,l-1,
        my(e=(b\3^j)%3-1,i=f*l+j);
        if(e,W+=e*(x^i+(-1)^f*x^(4*l-1-i));h++));
      if(!W,next);
      my(facs=factor(W)[,1]);
      for(i=1,#facs,
        my(P=facs[i]);
        if(P!=polrecip(P)||poliscyclo(P),next);
        if(!mapisdefined(scores,P,&v),v=0);
        mapput(scores,P,v+2^(l-h))));
    my(tab=Mat(scores));
    for(i=1,matsize(tab)[1],
      if(tab[i,2]>=cut,mapput(C,tab[i,1],1))));
  if(#C,Mat(C)[,1]~,[])
};
first_above(P,K)={
  my(A=[0],pw=Mod(1,P),n=0);
  while(#A<=K,
    A=setunion(A,Set(vector(#A,j,lift(A[j]+pw))));
    pw*=Mod(x,P);n++);
  n
};
{
my(C=catalog(7,64));
if(#C!=4 || sum(j=1,#C,poldegree(C[j]))!=28,error("candidate degrees"));
for(j=1,#C,if(first_above(C[j],4096)!=13,error("first width")));
}
~~~
