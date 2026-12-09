// 32-bit Galois LFSR (taps 32, 22, 2, 1) with seed load and a byte scrambler output.
module lfsr32 (
    input             clk,
    input             rst,
    input             load,
    input      [31:0] seed,
    input      [7:0]  data,
    output     [7:0]  scrambled,
    output reg [31:0] state
);
  wire fb = state[0];
  wire [31:0] next = {fb, state[31:1]} ^ (fb ? 32'h80200003 : 32'h0);
  assign scrambled = data ^ state[7:0] ^ state[31:24];
  always @(posedge clk) begin
    if (rst)       state <= 32'hACE1ACE1;
    else if (load) state <= seed;
    else           state <= next;
  end
endmodule
