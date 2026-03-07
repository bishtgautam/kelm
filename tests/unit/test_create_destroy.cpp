#include "ELMxx.h"
#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

// Test fixture for ELMxx basic tests
class ELMxxBasicTest : public ::testing::Test {
protected:
  void SetUp() override {
    // Kokkos is initialized in main()
  }

  void TearDown() override {
    // Cleanup if needed
  }
};

// Test: Create and destroy ELMxx state
TEST_F(ELMxxBasicTest, CreateAndDestroy) {
  ELMxxState state = nullptr;
  ELMxxErrorCode ierr;
  const int numNaturalColumns = 10;
  const int numNaturalPatches = 10;

  // Create state
  ELMxxCreate(numNaturalColumns, numNaturalPatches, &state, &ierr);

  ASSERT_EQ(ierr, ELMXX_SUCCESS) << "ELMxxCreate should succeed";
  ASSERT_NE(state, nullptr) << "State should not be null after creation";

  // Destroy state
  ELMxxDestroy(&state, &ierr);

  ASSERT_EQ(ierr, ELMXX_SUCCESS) << "ELMxxDestroy should succeed";
  ASSERT_EQ(state, nullptr) << "State should be null after destruction";
}

// Test: Create with invalid arguments
TEST_F(ELMxxBasicTest, CreateWithInvalidArguments) {
  ELMxxState state = nullptr;
  ELMxxErrorCode ierr;

  // Zero columns
  ELMxxCreate(0, 10, &state, &ierr);
  EXPECT_EQ(ierr, ELMXX_ERR_INVALID_ARGUMENT) << "Should fail with zero columns";

  // Zero patches
  ELMxxCreate(10, 0, &state, &ierr);
  EXPECT_EQ(ierr, ELMXX_ERR_INVALID_ARGUMENT) << "Should fail with zero patches";

  // Negative columns
  ELMxxCreate(-5, 10, &state, &ierr);
  EXPECT_EQ(ierr, ELMXX_ERR_INVALID_ARGUMENT)
      << "Should fail with negative columns";

  // Negative patches
  ELMxxCreate(10, -5, &state, &ierr);
  EXPECT_EQ(ierr, ELMXX_ERR_INVALID_ARGUMENT)
      << "Should fail with negative patches";

  // Null status pointer — should not crash
  ELMxxCreate(10, 10, &state, nullptr);
  EXPECT_EQ(state, nullptr)
      << "State should remain null when status is nullptr";
}

// Test: Destroy with invalid arguments
TEST_F(ELMxxBasicTest, DestroyWithInvalidArguments) {
  ELMxxErrorCode ierr;

  // Null state pointer
  ELMxxDestroy(nullptr, &ierr);
  EXPECT_EQ(ierr, ELMXX_ERR_INVALID_ARGUMENT)
      << "Should fail with null state pointer";

  // Already-null state
  ELMxxState state = nullptr;
  ELMxxDestroy(&state, &ierr);
  EXPECT_EQ(ierr, ELMXX_ERR_INVALID_ARGUMENT)
      << "Should fail with already null state";
}

// Main function to initialize Kokkos and run tests
int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);

  Kokkos::initialize(argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();

  return result;
}
