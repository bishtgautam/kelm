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

// Test: Create and destroy ELMxx model
TEST_F(ELMxxBasicTest, CreateAndDestroy) {
  ELMxxType elm = nullptr;
  ELMxxErrorCode ierr;
  const int numNaturalColumns = 10;
  const int numNaturalPatches = 10;

  // Create model
  ELMxxCreate(numNaturalColumns, numNaturalPatches, 0, &elm, &ierr);

  ASSERT_EQ(ierr, ELMXX_SUCCESS) << "ELMxxCreate should succeed";
  ASSERT_NE(elm, nullptr) << "Model should not be null after creation";

  // Destroy model
  ELMxxDestroy(&elm, &ierr);

  ASSERT_EQ(ierr, ELMXX_SUCCESS) << "ELMxxDestroy should succeed";
  ASSERT_EQ(elm, nullptr) << "Model should be null after destruction";
}

// Test: Create with invalid arguments
TEST_F(ELMxxBasicTest, CreateWithInvalidArguments) {
  ELMxxType elm = nullptr;
  ELMxxErrorCode ierr;

  // Zero columns
  ELMxxCreate(0, 10, 0, &elm, &ierr);
  EXPECT_EQ(ierr, ELMXX_ERR_INVALID_ARGUMENT) << "Should fail with zero columns";

  // Zero patches
  ELMxxCreate(10, 0, 0, &elm, &ierr);
  EXPECT_EQ(ierr, ELMXX_ERR_INVALID_ARGUMENT) << "Should fail with zero patches";

  // Negative columns
  ELMxxCreate(-5, 10, 0, &elm, &ierr);
  EXPECT_EQ(ierr, ELMXX_ERR_INVALID_ARGUMENT)
      << "Should fail with negative columns";

  // Negative patches
  ELMxxCreate(10, -5, 0, &elm, &ierr);
  EXPECT_EQ(ierr, ELMXX_ERR_INVALID_ARGUMENT)
      << "Should fail with negative patches";

  // Negative urban landunits
  ELMxxCreate(10, 10, -1, &elm, &ierr);
  EXPECT_EQ(ierr, ELMXX_ERR_INVALID_ARGUMENT)
      << "Should fail with negative urban landunits";

  // Null status pointer — should not crash
  ELMxxCreate(10, 10, 0, &elm, nullptr);
  EXPECT_EQ(elm, nullptr)
      << "Model should remain null when status is nullptr";
}

// Test: Destroy with invalid arguments
TEST_F(ELMxxBasicTest, DestroyWithInvalidArguments) {
  ELMxxErrorCode ierr;

  // Null model pointer
  ELMxxDestroy(nullptr, &ierr);
  EXPECT_EQ(ierr, ELMXX_ERR_INVALID_ARGUMENT)
      << "Should fail with null model pointer";

  // Already-null model
  ELMxxType elm = nullptr;
  ELMxxDestroy(&elm, &ierr);
  EXPECT_EQ(ierr, ELMXX_ERR_INVALID_ARGUMENT)
      << "Should fail with already null model";
}

// Main function to initialize Kokkos and run tests
int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);

  Kokkos::initialize(argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();

  return result;
}
