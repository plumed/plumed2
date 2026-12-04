.PHONY: all install clean
all:
	$(EXTENSION_PYTHON) extensions/build.py build
install:
	$(EXTENSION_PYTHON) extensions/build.py install --destdir "$(DESTDIR)"
clean:
	rm -rf _extensions
