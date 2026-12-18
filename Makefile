# The whole suite. Each layer adds one line.
test:
	@$(MAKE) --no-print-directory -C sim test

.PHONY: test
