PY ?= python3
export PYTHONPATH := src

.PHONY: all synth run test clean
all: synth run

synth:
	$(PY) -m proteoflow synth --out data/synthetic

run:
	$(PY) -m proteoflow run --config config/params.yaml

test:
	$(PY) -m unittest discover -s tests -v

clean:
	rm -rf results
