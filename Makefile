BINARY_DIR = bin

all: pulse

pulse:
	go build -o $(BINARY_DIR)/pulse ./cmd/pulse

install: pulse
	cp $(BINARY_DIR)/pulse /usr/local/bin/

clean:
	rm -rf $(BINARY_DIR)

test:
	go test ./...

.PHONY: all pulse install clean test
