# Sprint 4.9 — ligação FO4 estruturada com memória quântica e adjunto preguiçoso

**Estado:** implementação e 30 testes aprovados localmente em `numpy`; **sem** SDP FO4, canonicalização de cone PSD ou prova QCS-01. **Contrato** `QCL-MATH-001/v0.2.1`. **FO/MIX/QC-CC/QCS-01 continuam UNKNOWN**.

## Problema e o que foi efetivamente implementado

No QCS-01 a entrada e saída externas são `P=(C.in,T.in)` e `F=(C.out,T.out)`, de dimensão 4; os quatro slots físicos continuam separados, com portas qubit `I1,O1,...,I4,O4`. A ordem dos tipos é uma das seis palavras `AABB,ABAB,ABBA,BAAB,BABA,BBAA`. Somente ao fornecer os operadores Choi dos canais `A`/`B` são identificadas as duas utilizações de cada caixa. Antes dessa identificação, a aplicação é **multilinear nos quatro slots independentes**.

O bloco geral terminal da família FO tem dimensão Hilbert 4096 e seria uma variável PSD **4096×4096**. **Não** instanciamos esse bloco e **não** parametrizamos o cone completo. Implementamos, em vez disso, uma **subfamília concreta** de combs FO: circuitos CPTP com uma memória quântica interna qubit. Cada circuito consiste em cinco operadores Choi locais 16×16:

- `K0 : P -> I1⊗M1`, dimensões 4→4;
- `K1,K2,K3 : Ok⊗Mk -> I{k+1}⊗M{k+1}`, dimensões 4→4;
- `K4 : O4⊗M4 -> F`, dimensões 4→4.

As convenções locais de ordem dos subsistemas constam dos nomes, e cada componente é validado como Hermitiano, PSD e TP. A estratégia de prova usa `SWAP` como pré/pós-processamento e identidade nas três pontes; isso **transmite o qubit de controle coerentemente na memória** enquanto o alvo percorre os quatro slots. Para canais unitários U1..U4 ela deve implementar exatamente o canal `Id_C ⊗ (U4 U3 U2 U1)`; essa igualdade foi testada contra construção independente da Choi 16×16, inclusive quando os U não comutam.

**Atenção:** preservar coerentemente o controle **nesse circuito específico** não resolve a simulação do *quantum switch*. O circuito implementa uma ordem física fixa para o alvo, independentemente do controle, e serve como fixture correta, não como candidato universal.

## Operador forward L sem W denso

Se `W` é o operador do comb e `J1..J4` os Chois dos slots na convenção `input⊗output`, a contração tem componentes

\[
L_J(W)_{pf,p'f'}=\sum_{s,s'}W_{psf,p's'f'}\prod_{k=1}^{4}(J_k)_{s_k,s'_k}.
\]

Aqui cada `s_k` corresponde a `(Ik,Ok)` e a regra equivale à transposição dos `Jk` dentro do traço de ligação. A implementação `forward(circuit,slots)` contrai **as nove pequenas matrizes Choi** (`K0`, quatro `J`, três pontes `K`, `K4`) por `numpy.einsum` com rótulos de linhas/colunas independentes. O tensor da memória aparece apenas como índices internos de dimensão 2, e o resultado externo é Choi 16×16. Não é criado um `W` 4096×4096.

O caminho de contração é inspecionado antes da execução usando `numpy.einsum_path`, com limite explícito de elementos intermediários; caso o plano ultrapasse o teto, o processo falha **antes** de materializar o intermediário. Este teto é um gate de **tamanho intermediário do link**, não uma estimativa de RAM de SDP.

## Adjunto L* — dois níveis distintos

Para `Y` no espaço de Choi externo 16×16, o adjunto Hilbert–Schmidt **da aplicação linear completa de ligação**, definido sobre operadores `W` de dimensão Hilbert 4096, tem entradas

\[
[L_J^*(Y)]_{psf,p's'f'}=Y_{pf,p'f'}\prod_{k=1}^{4}\overline{(J_k)_{s_k,s'_k}}.
\]

`FourSlotAdjointKernel` implementa **consulta por entrada** da matriz resultante, sem alocar a matriz 4096×4096; a alocação densa é explicitamente recusada. A conjugação complexa é essencial quando `J` é não real. Para o comb construído a partir dos cinco mapas locais, `overlap_with_circuit` avalia a contração por outra rede tensorial independente do forward. Foi testada a identidade complexa (Y e os Jk **não** precisam ser Hermitianos para o teste algébrico):

\[
\langle L_J(W),Y\rangle_{HS}=\langle W,L_J^*(Y)\rangle_{HS}.
\]

Foram testados também elementos individuais em 4096 índices e a identidade de adjunção para somas lineares de circuitos com coeficientes complexos; tal soma **não necessariamente é um comb físico** e aparece apenas como teste algébrico da linearidade.

**Limite fundamental:** ter acesso preguiçoso às entradas de `L*` **não implica possuir um solver matrix-free para o cone PSD completo**, nem um adjunto de uma parametrização universal otimizada de FO. O próximo desafio é conectar representações reduzidas a restrições causais completas e demonstrar equivalência antes de interpretar qualquer ótimo.

## Testes e métricas locais

- **30/30 testes aprovados**, abrangendo as seis ordens, interações H/S complexas, cadeia unitária e canais CPTP ruidosos via Kraus, controle coerente, multilinearidade independente por slot, caráter quadrático depois da identificação A1=A2, rótulos explícitos, validações físicas, rejeição de alocação perigosa e adulteração de relatório ou hashes.
- Em execução local de seis ordens: máximo erro Frobenius do forward em relação à Choi unitária CT independente `1.2655e-16`; maior erro absoluto de adjunto complexo `1.4055e-15`.
- Maior intermediário planejado por contração: **256 elementos complex128**, ou **4096 bytes** por intermediário máximo. Isso **não** mede alocações totais (temporários, BLAS, runtime) nem consumo de um solver.
- A matriz densa terminal exigiria **268.435.456 bytes** (256 MiB) somente para seus dados complex128.
- A medição local do runner registrou tempo e `ru_maxrss` cumulativo; estes valores são específicos do ambiente. O verificador externo recalcula todos os erros e valida os arquivos-fonte por SHA-256, mas **não valida independentemente o RSS observado**.
- Nenhuma das **1.225 igualdades da base 35×35** foi testada neste benchmark: a base é validada como referência, não inserida na rede de teste.

## Reproduzir no Mac

```bash
cd ~/Documents/Lab/quantum-causality-lab
git pull origin main

OPENBLAS_NUM_THREADS=1 .venv312/bin/python -m pytest tests/test_qcs01_fo4_structured_link.py -q

OPENBLAS_NUM_THREADS=1 .venv312/bin/python scripts/run_qcs01_fo4_structured_link.py \
  --max-intermediate-elements 65536 \
  --output evidence/qcs01-fo4-structured-link-local.json

.venv312/bin/python scripts/verify_qcs01_fo4_structured_link.py \
  evidence/qcs01-fo4-structured-link-local.json
```

Esperado: `30 passed`, seis ordens e erros pequenos, `valid_numeric_structured_link=true`, `verifier_solver_calls=0` e `qcs01_status=UNKNOWN`. Nenhuma execução de CVXPY ou Clarabel é iniciada.

## Próximos portões de pesquisa

1. Generalizar o link para **operadores de processo W arbitrários via tensor network** e testar explicitamente as cinco igualdades causais em versões pequenas; não confundir uma subfamília circuital com o cone FO completo.
2. Investigar decomposições de simetria / representação que preservem o cone PSD e as restrições de causalidade; prova de equivalência obrigatória.
3. Construir operador de restrições em base 35×35 e seu verdadeiro adjunto para um espaço reduzido *solver-ready*, com estimativas de memória e testes contra famílias conhecidas.
4. Formar separadamente MIX e QC-CC por condições próprias; não deduzir resultados de uma única ordem nem da fixture de memória.

**Conclusão científica:** infraestrutura de ligação e adjunção validada num subconjunto físico coerente de FO4. **Nenhuma solução ou impossibilidade para QCS-01.**
