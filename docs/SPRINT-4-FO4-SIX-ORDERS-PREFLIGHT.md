# Sprint 4.8 — QCS-01: preflight das seis ordens FO de quatro slots

**Versão proposta:** 0.4.8a1 · **Contrato:** `QCL-MATH-001/v0.2.1` · **Status:** capacidade e rótulos físicos implementados e verificáveis, **nenhum SDP de simulação FO com quatro slots canonicalizado ou resolvido**. QCS-01 = `UNKNOWN`.

## Contrato físico preservado

- Interfaces externas: **P = C.in ⊗ T.in**, dimensão 4; **F = C.out ⊗ T.out**, dimensão 4.
- Quatro slots físicos com entradas e saídas qubit, sempre independentes **antes** da ligação: `A1`, `A2`, `B1`, `B2`. A identificação `J_A1=J_A2=J_A` e `J_B1=J_B2=J_B` só acontece na **substituição das caixas**.
- Ordens FO de *tipos*: `AABB`, `ABAB`, `ABBA`, `BAAB`, `BABA`, `BBAA`. Cada ordem possui uma rotulagem física cronológica canônica (por exemplo `ABBA` → `A1,B1,B2,A2`). A simetria entre os dois usos da mesma caixa identifica permutações de seus índices para a finalidade da classe FO, **não** autoriza colapsar seus portos tensoriais.
- **FO é a união** dos seis conjuntos fixos; resolver ABAB não resolve FO. **MIX é um envoltório convexo** com testes/variáveis subnormalizados que exigem outra formulação. **QC-CC** exige os históricos causais e restrições de fluxo da Proposição 5 de Wechs et al.; seis ordens não representam o cone QC-CC.

## Dimensões exatas por ordem, sem alocação densa

A hierarquia do comb é `W1` sobre `P,I1`; `W2` sobre `P,I1,O1,I2`; `W3` sobre `P,I1,O1,I2,O2,I3`; `W4` sobre `P,I1,O1,I2,O2,I3,O3,I4`; e a variável terminal `WF` sobre `P,I1,O1,I2,O2,I3,O3,I4,O4,F`.

| Bloco PSD | Dimensão Hilbert | Parâmetros Hermitianos reais |
|---|---:|---:|
| W1 | 8 | 64 |
| W2 | 32 | 1.024 |
| W3 | 128 | 16.384 |
| W4 | 512 | 262.144 |
| WF | 4.096 | 16.777.216 |
| **Total por ordem** | — | **17.056.832** |

Cada bloco Hermitiano completo `d×d` utiliza `d²` variáveis escalares reais. O armazenamento **apenas dos valores complex128 dos cinco blocos** é `272.909.312 bytes ≈ 260,27 MiB`; isso **não** inclui canonicalização, matrizes de restrição nem estruturas de solver, e **não** pode ser usado como estimativa de RAM suficiente.

As cinco igualdades de causalidade determinística são

\[
\operatorname{Tr}_{I_1}W_1=I_P,
\quad\operatorname{Tr}_{I_k}W_k=W_{k-1}\otimes I_{O_{k-1}}\;(k=2,3,4),
\quad\operatorname{Tr}_F W_F=W_4\otimes I_{O_4}.
\]

A contagem de **entradas Hermitianas reais brutas de igualdade** é `16+256+4096+65536+1048576 = 1.118.480`. A interface externa tem Choi `16×16`; no ensaio de igualdade exata da base de `35²=1225` pares são **313.600** entradas escalares reais adicionais. Total bruto **1.432.080**, não um posto de restrições independentes, nem a forma canonicalizada.

**Importante:** são números **por uma ordem FO**. Multiplicar por seis pode informar uma estimativa bruta de armazenamento de seis blocos independentes, mas **não** cria corretamente as normalizações subnormalizadas e as ligações do cone MIX.

## Base congelada e igualdade universal

O preflight lê `evidence/basis-35-manifest.json`, exige os **35 índices ordenados exatos** congelados, `basis_id`, `rank`, `selection_sha256` e `rotation_order_sha256`. Ele registra SHA-256 dos bytes atuais do manifesto. **Não reexecuta a demonstração de posto exato** da Sprint 2; o arquivo de certificado existente deve continuar auditável independentemente.

A igualdade em todos os `35×35` pares para uma **mesma** estratégia implicaria igualdade exata na família bilinear de Chois com duas cópias de cada canal sob as hipóteses da base. Este preflight apenas **conta** as restrições potenciais; **não** constrói a aplicação linear que as liga a `WF`, tampouco prova uma igualdade.

Para **aproximação**, a extensão da malha à família contínua exige margens de erro e cotas verificadas de condicionamento `κ`. O inventário **não** transforma erro de Frobenius em erro minimax de norma diamante.

## Gate de segurança e testes

`src/qclab/qcs01_fo4_preflight.py` computa dimensões simbólicas, verifica as seis ordens e recusa campos inesperados. Os arquivos `scripts/run_qcs01_fo4_preflight.py` e `scripts/verify_qcs01_fo4_preflight.py` geram e reconstroem um relatório com hashes SHA-256, **sem criar matrizes `4096×4096`** e sem importar CVXPY.

O gate **bloqueia** qualquer execução densa enquanto (a) a contagem exceder o teto de variáveis ou (b) não houver estimativa **medida** de RAM de canonicalização e solver, mesmo que o limite de RAM arbitrário seja elevado. Também testa multilinearidade do tensor de Chois em **cada um dos quatro slots independentes**, o caráter **não linear** após identificar os dois usos de A e a distinção entre rótulos físicos e tipos.

### Comandos no Mac

```bash
cd ~/Documents/Lab/quantum-causality-lab
git pull origin main

OPENBLAS_NUM_THREADS=1 .venv312/bin/python -m pytest \
  tests/test_qcs01_fo4_preflight.py -q

OPENBLAS_NUM_THREADS=1 .venv312/bin/python scripts/run_qcs01_fo4_preflight.py \
  --ram-budget-gib 8 \
  --output evidence/qcs01-fo4-six-orders-preflight-local.json

.venv312/bin/python scripts/verify_qcs01_fo4_preflight.py \
  evidence/qcs01-fo4-six-orders-preflight-local.json
```

**Esperado:** `BLOCKED` nas seis ordens, `solver_executed=false`, `qcs01_status=UNKNOWN` e `valid_symbolic_preflight=true` no verificador. Um resultado `BLOCKED` **não** significa inviabilidade física da estratégia FO; significa que a implementação densa ainda não atende ao gate computacional.

## Evidência da Sprint 4.7

A saída fornecida pelo operador em 19/11/2026 reportou quatro estados Clarabel `optimal`, objetivos sequencial ≈`0.8003814579` e paralelo ≈`0.7810025161`, gap ≈`0.0193789418`, e verificador sem chamadas ao solver. Uma **transcrição somente do console** está em `evidence/fo-two-slot-noisy-separation-console-user-run.json`; os **bytes do JSON completo de witness no Mac não foram enviados e não podem ser re-hasheados de forma independente nesta etapa**. O certificado racional original da Sprint 4.7 permanece no arquivo próprio.

## Próximos portões obrigatórios (não implementados)

1. Construir um **operador linear de ligação** de quatro slots que respeite rótulos, perca de canais e a ordem de Choi, testado contra circuitos FO explícitos com entrada/saída CT, sem materializar o cone 4096×4096.
2. Desenvolver redução por estrutura/simetria, **demonstrando** equivalência antes de substituir o espaço de otimização; incluir acesso estruturado ou *matrix-free* apenas se o solver realmente suportar essas restrições.
3. Definir a viabilidade exata FO para cada uma das seis ordens com a **mesma estratégia** aplicada simultaneamente aos 1.225 pares congelados; só então estudar MIX por blocos subnormalizados. A prova de QCS-01 requer, finalmente, QC-CC e certificado de infeasibilidade rigoroso ou estratégia construtiva completa.

**Limite científico:** FO, MIX e QC-CC para QCS-01 continuam `UNKNOWN`. Nenhum certificado de inviabilidade/viabilidade foi obtido.
