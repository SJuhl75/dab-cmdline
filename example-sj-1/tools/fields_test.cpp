// Isolierter Test des Bitfeld-Parsers: PC(5,0) mit Wert 12 = Bits 01100
#include <iostream>
#include <vector>
#include <mutex>
std::mutex data_mutex;
void ssrz_listener(std::vector<uint8_t>);
#include "../ssrzrcv.cpp"

int main() {
    std::vector<uint8_t> bits = {0, 1, 1, 0, 0,   0, 0, 0, 0};  // 12 in 5 Bit (MSB first)
    int v95 = fields(bits, 95, -1, -1, -1, true);   // ZDF095 PC(5,0), +1 offset
    std::cout << "ZDF095 = " << v95 << " (erwartet 13), Restbits=" << bits.size() << "\n";

    std::vector<uint8_t> b2 = {0, 1, 1, 1};         // p=14 in PC(4,0) = 1110? -> 14
    int v96 = fields(b2, 96, -1, -1, -1, true);
    std::cout << "ZDF096 = " << v96 << " (erwartet 14), Restbits=" << b2.size() << "\n";
    return 0;
}
