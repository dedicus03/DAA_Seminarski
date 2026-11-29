CXX = g++
CXXFLAGS = -Wall -Wextra -Wno-missing-field-initializers -std=c++17 -O2 -pthread
LDFLAGS = -pthread

fft_compression: main.o fft.o complex.o rle.o
	$(CXX) $(LDFLAGS) -o $@ $^

main.o: src/main.cpp src/fft.hpp src/complex.hpp src/rle.hpp
	$(CXX) $(CXXFLAGS) -c -o $@ $<

fft.o: src/fft.cpp src/fft.hpp src/complex.hpp
	$(CXX) $(CXXFLAGS) -c -o $@ $<

complex.o: src/complex.cpp src/complex.hpp
	$(CXX) $(CXXFLAGS) -c -o $@ $<

rle.o: src/rle.cpp src/rle.hpp src/complex.hpp
	$(CXX) $(CXXFLAGS) -c -o $@ $<

.PHONY: clean install-desktop uninstall-desktop

install-desktop: fft_compression
	mkdir -p "$(HOME)/.local/share/mime/packages" "$(HOME)/.local/share/applications"
	cp desktop/rle-fourier.xml "$(HOME)/.local/share/mime/packages/rle-fourier.xml"
	sed "s|@EXEC_PATH@|$(CURDIR)/fft_compression|g" desktop/rle-viewer.desktop.in > "$(HOME)/.local/share/applications/rle-viewer.desktop"
	update-mime-database "$(HOME)/.local/share/mime"
	xdg-mime default rle-viewer.desktop application/x-rle-fourier

uninstall-desktop:
	rm -f "$(HOME)/.local/share/mime/packages/rle-fourier.xml" "$(HOME)/.local/share/applications/rle-viewer.desktop"
	update-mime-database "$(HOME)/.local/share/mime"

clean:
	rm -f fft.o complex.o rle.o fft_compression main.o compressed.png compressed.rle
