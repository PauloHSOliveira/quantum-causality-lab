# Quantum Causality Lab — Sprint 0 (protótipo executável)

**Estado:** Sprint 0 **iniciada, não concluída**. Versão do protótipo `0.0.1`; documentos científicos de referência `v0.2.1`.

## Conteúdo

- `src/qclab/channels.py`: Choi não normalizada, portas rotuladas, operações CPTP, composição, *link product*, quantum switch e fixture adaptativa de quatro slots.
- `src/qclab/exact.py`: campo exato `Q(sqrt(5))`, 120 quatérnions, 60 rotações, vértices preservados, funções de transferência Pauli.
- `src/qclab/certificates.py`: testemunhas explícitas de menor não nulo em corpos finitos.
- `src/qclab/validation.py`: certificado dual didático para cone PSD (não QC-CC).
- `tests/`: suíte automatizada de canais, geometria exata, multilinearidade e dual didático.
- `scripts/run_sprint0.py`: gera dados exatos, prova de posto e diagnóstico numérico.
- `scripts/estimate_sdp_memory.py`: estimativa dimensional preliminar **sem alocação dos blocos**.
- `evidence/`: saída reproduzível dos testes, matrizes exatas e certificados.
- `docs/SPRINT-0-STATUS.md`: pendências verificadas por identificador do checklist.
- `docs/BASELINE-AND-LICENSE.md`: escopo da comparação acadêmica, GPL-3.0 e limites.
- `docs/specs-v0.2.1/`: documentos normativos originais copiados para referência.

## Executar

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -e '.[dev]'
python -m pytest
python scripts/run_sprint0.py
python scripts/estimate_sdp_memory.py
```

**Requisitos:** Python >=3.10, NumPy e pytest. Não depende de MATLAB, Qiskit ou solvers comerciais nesta fase.

## Invariantes demonstrados no protótipo

1. `J_E=(id⊗E)|Ω><Ω|` não normalizada, ordem `input⊗output`.
2. `J_D=I₄/2`, canal unitário e aplicação de Choi consistentes.
3. Link de E:X→Y e F:Y→Z coincide com composição Kraus.
4. Quantum switch preserva interferência coerente, diferentemente de uma mistura clássica.
5. Multilinearidade nos slots independentes, mesmo no circuito com ramificação clássica simples.
6. Dependência geralmente **quadrática** após identificar dois acessos ao mesmo canal.
7. Grupo icosaédrico gerado com 60 rotações **exatas**, preservando 12 vértices, e posto 35 certificado por menor modular não nulo e limite superior teórico.

## Fora do escopo desta entrega

- SDP FO/MIX/QC-CC e transcrição completa da Proposição 5.
- Certificação numérica de inviabilidade do QCS-01.
- Base mínima definitiva com hash de publicação (Sprint 2); o conjunto de pivôs atual é exploratório.
- Visualização 3D e API (sprints posteriores).

**Não reutilizamos código GPL-3.0 da referência**; consulte `docs/BASELINE-AND-LICENSE.md`.
