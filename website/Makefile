# Generates the web site in the directory "build", using Pandoc.

PAGES=	index download manual issues authors links

all:
	mkdir -p build
	cp -R assets css img build
	set -e; for page in $(PAGES); do \
		pandoc -f markdown-auto_identifiers-smart -t html \
			--template=template.html \
			--metadata pagetitle="MrBayes | $$page" \
			-V page="$$page" -V "$$page"=true \
			-o "build/$$page.html" "$$page.md"; \
	done

clean:
	rm -rf build

.PHONY: all clean
